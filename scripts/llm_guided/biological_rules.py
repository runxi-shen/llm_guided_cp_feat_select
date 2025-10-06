#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "pandas",
#     "pyyaml",
#     "pronto",
# ]
# ///
"""
Biological Validation Rules for CellProfiler Features

Validates whether features make biological sense based on compartment-channel
compatibility using rule-based logic and Gene Ontology hierarchies.

Usage:
    from biological_rules import BiologicalValidator, validate_feature_set

    validator = BiologicalValidator(
        config_path="data/processed/llm_configs/compartment_rules.yaml"
    )

    result = validator.validate_feature(feature)
    print(f"Status: {result.status}, Reason: {result.reason}")
"""

import yaml
from pathlib import Path
from enum import Enum
from dataclasses import dataclass
from typing import List, Dict, Optional
import pandas as pd

# Import from our modules
import sys
sys.path.append(str(Path(__file__).parent))
from feature_parser import parse_feature_name, FeatureName
from go_fetcher import get_go_ontology, validate_channel_compartment


class ValidationStatus(Enum):
    """Feature validation status."""
    VALID = "VALID"
    SUSPICIOUS = "SUSPICIOUS"
    INVALID = "INVALID"
    SKIPPED = "SKIPPED"  # For metadata or features that don't need validation


@dataclass
class ValidationResult:
    """Result of feature validation."""
    feature_name: str
    status: ValidationStatus
    reason: str
    compartment: Optional[str] = None
    channel: Optional[str] = None
    category: Optional[str] = None


class BiologicalValidator:
    """
    Validates CellProfiler features against biological rules.

    Combines rule-based validation (from YAML config) with Gene Ontology
    hierarchical validation for comprehensive biological checking.
    """

    def __init__(self, config_path: str, use_go: bool = True):
        """
        Initialize the validator.

        Args:
            config_path: Path to compartment_rules.yaml
            use_go: Whether to use Gene Ontology for validation (default: True)
        """
        self.config_path = Path(config_path)
        self.use_go = use_go

        # Load rules from YAML
        with open(self.config_path, 'r') as f:
            self.config = yaml.safe_load(f)

        self.compartment_rules = self.config['compartment_channel_rules']
        self.correlation_rules = self.config.get('correlation_rules', {})
        self.morphological_config = self.config.get('morphological_features', {})

        # Load GO ontology if enabled
        self.ontology = None
        if self.use_go:
            try:
                self.ontology = get_go_ontology()
                print("✓ GO ontology loaded for validation")
            except Exception as e:
                print(f"Warning: Could not load GO ontology: {e}")
                print("  Falling back to rule-based validation only")
                self.use_go = False

    def _check_rule_based(self, feature: FeatureName) -> ValidationStatus:
        """
        Check validation using rule-based approach (YAML config).

        Args:
            feature: Parsed feature name

        Returns:
            ValidationStatus
        """
        compartment = feature.compartment
        channel = feature.channel

        # Skip if no channel (morphological features)
        if channel is None:
            return ValidationStatus.VALID

        # Get rules for this compartment
        if compartment not in self.compartment_rules:
            return ValidationStatus.VALID  # Unknown compartment, assume valid

        rules = self.compartment_rules[compartment]

        # Check forbidden
        if channel in rules.get('forbidden', []):
            return ValidationStatus.INVALID

        # Check suspicious
        if channel in rules.get('suspicious', []):
            return ValidationStatus.SUSPICIOUS

        # Check allowed
        if channel in rules.get('allowed', []):
            return ValidationStatus.VALID

        # Not in any list - assume suspicious
        return ValidationStatus.SUSPICIOUS

    def _check_go_based(self, feature: FeatureName) -> Optional[ValidationStatus]:
        """
        Check validation using Gene Ontology hierarchy.

        Args:
            feature: Parsed feature name

        Returns:
            ValidationStatus or None if GO check not applicable
        """
        if not self.use_go or not self.ontology:
            return None

        channel = feature.channel
        compartment = feature.compartment

        if channel is None:
            return None

        # Use GO validation
        try:
            go_result = validate_channel_compartment(channel, compartment, self.ontology)
            if go_result['valid']:
                return ValidationStatus.VALID
            else:
                return ValidationStatus.INVALID
        except Exception:
            return None

    def _validate_correlation(self, feature: FeatureName) -> ValidationResult:
        """
        Special handling for Correlation features with multiple channels.

        Args:
            feature: Parsed correlation feature

        Returns:
            ValidationResult
        """
        # Extract channels from specifiers for correlation features
        # E.g., Cells_Correlation_Correlation_DNA_ER -> channels: [DNA, ER]
        # Or Cells_Correlation_RWC_AGP_GFP -> channels: [AGP, GFP]

        channels = []
        if feature.channel:
            channels.append(feature.channel)
        channels.extend(feature.specifiers)

        # Filter out numeric specifiers
        channels = [c for c in channels if not c.isdigit()]

        if len(channels) < 2:
            # Not a multi-channel correlation
            return self._validate_single_channel(feature)

        # Check if both channels are valid in this compartment
        if self.correlation_rules.get('require_both_channels_valid', True):
            statuses = []
            for chan in channels:
                # Create temporary feature for each channel
                temp_feature = FeatureName(
                    raw_name=feature.raw_name,
                    compartment=feature.compartment,
                    category=feature.category,
                    measurement=feature.measurement,
                    channel=chan,
                    specifiers=[]
                )
                result = self._validate_single_channel(temp_feature)
                statuses.append(result.status)

            # If any channel is invalid, correlation is invalid
            if ValidationStatus.INVALID in statuses:
                return ValidationResult(
                    feature_name=feature.raw_name,
                    status=ValidationStatus.INVALID,
                    reason=f"One or more channels ({', '.join(channels)}) invalid in {feature.compartment}",
                    compartment=feature.compartment,
                    channel=f"{channels[0]}_{channels[1]}",
                    category=feature.category
                )

            # If any is suspicious, correlation is suspicious
            if ValidationStatus.SUSPICIOUS in statuses:
                return ValidationResult(
                    feature_name=feature.raw_name,
                    status=ValidationStatus.SUSPICIOUS,
                    reason=f"Correlation of {channels[0]} and {channels[1]} is unusual in {feature.compartment}",
                    compartment=feature.compartment,
                    channel=f"{channels[0]}_{channels[1]}",
                    category=feature.category
                )

        # Check for suspicious correlations
        suspicious_corr = self.correlation_rules.get('suspicious_correlations', [])
        for corr_pair in suspicious_corr:
            if set(channels) == set(corr_pair):
                return ValidationResult(
                    feature_name=feature.raw_name,
                    status=ValidationStatus.SUSPICIOUS,
                    reason=f"Correlation between {channels[0]} and {channels[1]} is biologically unusual",
                    compartment=feature.compartment,
                    channel=f"{channels[0]}_{channels[1]}",
                    category=feature.category
                )

        # Otherwise valid
        return ValidationResult(
            feature_name=feature.raw_name,
            status=ValidationStatus.VALID,
            reason=f"Correlation of {channels[0]} and {channels[1]} is valid in {feature.compartment}",
            compartment=feature.compartment,
            channel=f"{channels[0]}_{channels[1]}",
            category=feature.category
        )

    def _validate_single_channel(self, feature: FeatureName) -> ValidationResult:
        """
        Validate a single-channel feature.

        Args:
            feature: Parsed feature name

        Returns:
            ValidationResult
        """
        # Check if this is a morphological feature (no channel validation needed)
        if feature.is_morphological():
            return ValidationResult(
                feature_name=feature.raw_name,
                status=ValidationStatus.VALID,
                reason=f"{feature.category} is morphological (channel-independent)",
                compartment=feature.compartment,
                channel=feature.channel,
                category=feature.category
            )

        # Get rule-based validation
        rule_status = self._check_rule_based(feature)

        # Get GO-based validation if available
        go_status = self._check_go_based(feature)

        # Combine results - GO takes precedence if available
        final_status = go_status if go_status is not None else rule_status

        # Generate reason
        channel_str = feature.channel if feature.channel else "no channel"
        if final_status == ValidationStatus.VALID:
            reason = f"{channel_str} is validly localized in {feature.compartment}"
        elif final_status == ValidationStatus.SUSPICIOUS:
            reason = f"{channel_str} in {feature.compartment} is unusual but possible"
        else:  # INVALID
            reason = f"{channel_str} should NOT be in {feature.compartment}"

        return ValidationResult(
            feature_name=feature.raw_name,
            status=final_status,
            reason=reason,
            compartment=feature.compartment,
            channel=feature.channel,
            category=feature.category
        )

    def validate_feature(self, feature: FeatureName) -> ValidationResult:
        """
        Validate a single feature.

        Args:
            feature: Parsed FeatureName object

        Returns:
            ValidationResult with status and reason
        """
        # Handle correlation features specially
        if feature.category == "Correlation":
            return self._validate_correlation(feature)
        else:
            return self._validate_single_channel(feature)

    def get_validation_reason(self, feature: FeatureName) -> str:
        """
        Get human-readable explanation for validation result.

        Args:
            feature: Parsed FeatureName object

        Returns:
            Detailed explanation string
        """
        result = self.validate_feature(feature)
        return result.reason


def validate_feature_set(
    feature_names: List[str],
    validator: BiologicalValidator,
    show_progress: bool = True
) -> pd.DataFrame:
    """
    Validate a set of features and return results as DataFrame.

    Args:
        feature_names: List of feature name strings
        validator: BiologicalValidator instance
        show_progress: Whether to show progress (default: True)

    Returns:
        DataFrame with columns:
        - feature_name
        - validation_status
        - reason
        - compartment
        - channel
        - category
    """
    results = []

    if show_progress:
        try:
            from tqdm import tqdm
            iterator = tqdm(feature_names, desc="Validating features")
        except ImportError:
            iterator = feature_names
    else:
        iterator = feature_names

    for fname in iterator:
        # Parse feature
        parsed = parse_feature_name(fname)

        if parsed is None:
            # Metadata column, skip
            results.append({
                'feature_name': fname,
                'validation_status': ValidationStatus.SKIPPED.value,
                'reason': 'Metadata column',
                'compartment': None,
                'channel': None,
                'category': None
            })
            continue

        # Validate
        result = validator.validate_feature(parsed)

        results.append({
            'feature_name': result.feature_name,
            'validation_status': result.status.value,
            'reason': result.reason,
            'compartment': result.compartment,
            'channel': result.channel,
            'category': result.category
        })

    return pd.DataFrame(results)


def test_biological_rules():
    """Test biological validation with example features."""
    print("=" * 80)
    print("Biological Validation Rules Test")
    print("=" * 80)

    # Initialize validator
    config_path = Path(__file__).parent.parent.parent / "data" / "processed" / "llm_configs" / "compartment_rules.yaml"
    validator = BiologicalValidator(config_path, use_go=True)

    # Test cases
    test_features = [
        "Nuclei_Intensity_MeanIntensity_Mito",  # INVALID - mito not in nucleus
        "Cytoplasm_Intensity_MeanIntensity_Mito",  # VALID
        "Nuclei_Intensity_MeanIntensity_DNA",  # VALID
        "Nuclei_Intensity_MeanIntensity_Actin",  # SUSPICIOUS - actin mostly cytoplasmic
        "Cytoplasm_Intensity_MeanIntensity_DNA",  # SUSPICIOUS/INVALID - DNA should be nuclear
        "Cells_Correlation_Correlation_DNA_Mito",  # VALID - both present in whole cell
        "Nuclei_Correlation_Correlation_DNA_Mito",  # INVALID - mito not in nucleus
        "Nuclei_AreaShape_Area",  # VALID - morphological
        "Cytoplasm_Texture_Variance_GFP_10_00_256",  # VALID - GFP generic
    ]

    print("\nValidating features:\n")
    for fname in test_features:
        parsed = parse_feature_name(fname)
        if parsed:
            result = validator.validate_feature(parsed)
            status_symbol = {
                ValidationStatus.VALID: "✓",
                ValidationStatus.SUSPICIOUS: "⚠",
                ValidationStatus.INVALID: "✗",
                ValidationStatus.SKIPPED: "-"
            }[result.status]

            print(f"{status_symbol} [{result.status.value}] {fname}")
            print(f"    {result.reason}\n")

    # Batch validation
    print("\n" + "=" * 80)
    print("Batch Validation Summary")
    print("=" * 80)

    df = validate_feature_set(test_features, validator, show_progress=False)
    print(f"\nTotal features: {len(df)}")
    print(f"Valid: {len(df[df['validation_status'] == 'VALID'])}")
    print(f"Suspicious: {len(df[df['validation_status'] == 'SUSPICIOUS'])}")
    print(f"Invalid: {len(df[df['validation_status'] == 'INVALID'])}")
    print(f"Skipped: {len(df[df['validation_status'] == 'SKIPPED'])}")


if __name__ == '__main__':
    test_biological_rules()

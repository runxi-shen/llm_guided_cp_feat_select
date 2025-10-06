#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "pandas",
# ]
# ///
"""
CellProfiler Feature Name Parser

Parses CellProfiler feature names into structured components for biological validation.

CellProfiler feature naming convention:
    {Compartment}_{Category}_{Measurement}_{Channel}_{Specifiers}

Examples:
    - Nuclei_AreaShape_Area
    - Cytoplasm_Intensity_MeanIntensity_Mito
    - Cells_Correlation_Correlation_DNA_ER
    - Cells_Texture_Variance_GFP_10_00_256

Usage:
    from feature_parser import parse_feature_name, get_all_compartments, get_all_channels

    feature = parse_feature_name("Nuclei_Intensity_MeanIntensity_DNA")
    print(f"Compartment: {feature.compartment}, Channel: {feature.channel}")
"""

from dataclasses import dataclass
from typing import List, Set, Optional
import re


# Known CellProfiler compartments
KNOWN_COMPARTMENTS = {
    'Nuclei', 'Cytoplasm', 'Cells',
    'Image',  # Whole image measurements
    'Experiment',  # Experiment-wide measurements
}

# Known CellProfiler measurement categories
KNOWN_CATEGORIES = {
    'AreaShape', 'Intensity', 'Correlation', 'Texture',
    'Granularity', 'RadialDistribution', 'Neighbors',
    'Location', 'Metadata', 'Count', 'Math', 'Number',
    'Parent', 'Children', 'FileName', 'PathName',
    'URL', 'Threshold', 'ExecutionTime', 'ModuleError',
}

# Known channel markers (common fluorescent markers and dyes)
KNOWN_CHANNELS = {
    # Organelle markers
    'DNA', 'DAPI', 'Hoechst',  # Nucleus
    'Mito', 'MitoTracker',  # Mitochondria
    'ER', 'PDI',  # Endoplasmic reticulum
    'Golgi', 'GM130',  # Golgi apparatus
    'Actin', 'Phalloidin',  # Actin cytoskeleton
    'Tubulin',  # Microtubules

    # Generic fluorophores
    'GFP', 'RFP', 'CFP', 'YFP', 'mCherry',
    'FITC', 'TRITC', 'Cy3', 'Cy5',
    'Alexa488', 'Alexa555', 'Alexa647',

    # Other common markers
    'AGP', 'TxControl', 'Brightfield',
    'Phase', 'DIC',
}

# Metadata columns that should be skipped
METADATA_PREFIXES = {
    'Metadata_', 'ImageNumber', 'ObjectNumber',
    'Number_Object', 'Count_', 'FileName_', 'PathName_',
    'URL_', 'ModuleError_', 'ExecutionTime_',
}


@dataclass
class FeatureName:
    """Structured representation of a CellProfiler feature name."""
    raw_name: str
    compartment: str  # Nuclei, Cytoplasm, Cells, Image, etc.
    category: str     # AreaShape, Intensity, Correlation, Texture, etc.
    measurement: str  # Area, MeanIntensity, Correlation, etc.
    channel: Optional[str]  # DNA, Mito, ER, GFP, etc. (or None)
    specifiers: List[str]  # Additional specifiers (e.g., scale parameters, directions)

    def __repr__(self):
        channel_str = f", channel={self.channel}" if self.channel else ""
        spec_str = f", specifiers={self.specifiers}" if self.specifiers else ""
        return (f"FeatureName(compartment={self.compartment}, category={self.category}, "
                f"measurement={self.measurement}{channel_str}{spec_str})")

    def is_channel_specific(self) -> bool:
        """Check if this feature is channel-specific."""
        return self.channel is not None

    def is_morphological(self) -> bool:
        """Check if this is a morphological (channel-independent) feature."""
        return self.category in {'AreaShape', 'Location', 'Neighbors'}

    def is_intensity_based(self) -> bool:
        """Check if this feature measures intensity."""
        return self.category in {'Intensity', 'Texture', 'Granularity', 'RadialDistribution'}


def parse_feature_name(feature_name: str) -> Optional[FeatureName]:
    """
    Parse a CellProfiler feature name into structured components.

    Args:
        feature_name: Raw feature name string

    Returns:
        FeatureName object, or None if this is a metadata column

    Examples:
        >>> parse_feature_name("Nuclei_AreaShape_Area")
        FeatureName(compartment=Nuclei, category=AreaShape, measurement=Area)

        >>> parse_feature_name("Cytoplasm_Intensity_MeanIntensity_Mito")
        FeatureName(compartment=Cytoplasm, category=Intensity, measurement=MeanIntensity, channel=Mito)

        >>> parse_feature_name("Cells_Correlation_Correlation_DNA_ER")
        FeatureName(compartment=Cells, category=Correlation, measurement=Correlation, channel=DNA, specifiers=['ER'])

        >>> parse_feature_name("Metadata_Well")
        None
    """
    # Skip metadata columns
    if any(feature_name.startswith(prefix) for prefix in METADATA_PREFIXES):
        return None

    # Split by underscore
    parts = feature_name.split('_')

    if len(parts) < 3:
        # Invalid feature name (too short)
        return None

    # Extract compartment (first part)
    compartment = parts[0]
    if compartment not in KNOWN_COMPARTMENTS:
        # Unknown compartment - might be custom, but we'll keep it
        pass

    # Extract category (second part)
    category = parts[1]
    if category not in KNOWN_CATEGORIES:
        # Unknown category - might be custom
        pass

    # Everything after compartment and category
    remaining_parts = parts[2:]

    # Find where the channel appears (if any)
    channel = None
    channel_idx = None

    for i, part in enumerate(remaining_parts):
        if part in KNOWN_CHANNELS:
            channel = part
            channel_idx = i
            break

    # Extract measurement and specifiers
    if channel_idx is not None:
        # Measurement is everything before the channel
        measurement_parts = remaining_parts[:channel_idx]
        measurement = '_'.join(measurement_parts) if measurement_parts else category

        # Specifiers are everything after the channel
        specifiers = remaining_parts[channel_idx + 1:]
    else:
        # No channel found - check if any part looks like a channel
        # Some features have numeric specifiers that might be confused with measurements
        # Strategy: last non-numeric parts before numeric parts are likely measurement

        # Find where numeric/parametric parts start
        numeric_start = len(remaining_parts)
        for i in range(len(remaining_parts) - 1, -1, -1):
            if remaining_parts[i].isdigit() or '_' not in feature_name:
                numeric_start = i
            else:
                break

        # Measurement is everything up to numeric parts
        if numeric_start == 0:
            measurement = category
            specifiers = remaining_parts
        else:
            measurement_parts = remaining_parts[:numeric_start]
            measurement = '_'.join(measurement_parts)
            specifiers = remaining_parts[numeric_start:]

    return FeatureName(
        raw_name=feature_name,
        compartment=compartment,
        category=category,
        measurement=measurement,
        channel=channel,
        specifiers=specifiers
    )


def get_all_compartments(feature_names: List[str]) -> Set[str]:
    """
    Extract all unique compartments from a list of feature names.

    Args:
        feature_names: List of feature name strings

    Returns:
        Set of compartment names

    Example:
        >>> features = ["Nuclei_AreaShape_Area", "Cytoplasm_Intensity_Mean_DNA"]
        >>> get_all_compartments(features)
        {'Nuclei', 'Cytoplasm'}
    """
    compartments = set()
    for fname in feature_names:
        parsed = parse_feature_name(fname)
        if parsed:
            compartments.add(parsed.compartment)
    return compartments


def get_all_channels(feature_names: List[str]) -> Set[str]:
    """
    Extract all unique channels from a list of feature names.

    Args:
        feature_names: List of feature name strings

    Returns:
        Set of channel names (excluding None)

    Example:
        >>> features = ["Nuclei_Intensity_Mean_DNA", "Cytoplasm_Intensity_Mean_Mito"]
        >>> get_all_channels(features)
        {'DNA', 'Mito'}
    """
    channels = set()
    for fname in feature_names:
        parsed = parse_feature_name(fname)
        if parsed and parsed.channel:
            channels.add(parsed.channel)
    return channels


def get_all_categories(feature_names: List[str]) -> Set[str]:
    """
    Extract all unique measurement categories from a list of feature names.

    Args:
        feature_names: List of feature name strings

    Returns:
        Set of category names
    """
    categories = set()
    for fname in feature_names:
        parsed = parse_feature_name(fname)
        if parsed:
            categories.add(parsed.category)
    return categories


def analyze_features(feature_names: List[str]) -> dict:
    """
    Analyze a list of features and return summary statistics.

    Args:
        feature_names: List of feature name strings

    Returns:
        Dictionary with analysis results
    """
    parsed_features = [parse_feature_name(f) for f in feature_names]
    parsed_features = [f for f in parsed_features if f is not None]

    compartments = get_all_compartments(feature_names)
    channels = get_all_channels(feature_names)
    categories = get_all_categories(feature_names)

    # Count features by compartment
    compartment_counts = {}
    for comp in compartments:
        compartment_counts[comp] = sum(1 for f in parsed_features if f.compartment == comp)

    # Count features by category
    category_counts = {}
    for cat in categories:
        category_counts[cat] = sum(1 for f in parsed_features if f.category == cat)

    # Count features by channel
    channel_counts = {}
    for chan in channels:
        channel_counts[chan] = sum(1 for f in parsed_features if f.channel == chan)

    # Count channel-specific vs morphological
    channel_specific = sum(1 for f in parsed_features if f.is_channel_specific())
    morphological = sum(1 for f in parsed_features if f.is_morphological())

    return {
        'total_features': len(parsed_features),
        'compartments': sorted(compartments),
        'channels': sorted(channels),
        'categories': sorted(categories),
        'compartment_counts': compartment_counts,
        'category_counts': category_counts,
        'channel_counts': channel_counts,
        'channel_specific_count': channel_specific,
        'morphological_count': morphological,
    }


# Test function
def test_parser():
    """Test the parser with randomly sampled features from sample_features.csv."""
    import pandas as pd
    import random
    from pathlib import Path

    # Load sample features
    sample_path = Path(__file__).parent.parent.parent / "data" / "interim" / "sample_features.csv"

    if not sample_path.exists():
        print(f"Error: {sample_path} not found. Run extract_sample.py first.")
        return

    df = pd.read_csv(sample_path, nrows=1)  # Just read header
    all_features = [col for col in df.columns if not col.startswith('Metadata_')]

    # Randomly sample features
    random.seed(42)
    test_cases = random.sample(all_features, min(15, len(all_features)))

    print("=" * 80)
    print("Feature Parser Test - Random Sample from sample_features.csv")
    print("=" * 80)

    for test in test_cases:
        result = parse_feature_name(test)
        print(f"\nInput: {test}")
        if result:
            print(f"  Compartment: {result.compartment}")
            print(f"  Category: {result.category}")
            print(f"  Measurement: {result.measurement}")
            print(f"  Channel: {result.channel}")
            print(f"  Specifiers: {result.specifiers}")
            print(f"  Is channel-specific: {result.is_channel_specific()}")
            print(f"  Is morphological: {result.is_morphological()}")
        else:
            print("  → Skipped (metadata)")

    print("\n" + "=" * 80)
    print("\nFull Dataset Analysis:")
    print("=" * 80)

    analysis = analyze_features(all_features)
    print(f"\nTotal features: {analysis['total_features']}")
    print(f"Compartments: {', '.join(analysis['compartments'])}")
    print(f"Channels: {', '.join(analysis['channels'])}")
    print(f"Categories: {', '.join(analysis['categories'])}")
    print(f"\nChannel-specific features: {analysis['channel_specific_count']}")
    print(f"Morphological features: {analysis['morphological_count']}")

    print("\nFeatures by compartment:")
    for comp, count in sorted(analysis['compartment_counts'].items()):
        print(f"  {comp}: {count}")

    print("\nFeatures by category:")
    for cat, count in sorted(analysis['category_counts'].items(), key=lambda x: -x[1]):
        print(f"  {cat}: {count}")

    print("\nFeatures by channel:")
    for chan, count in sorted(analysis['channel_counts'].items()):
        print(f"  {chan}: {count}")


if __name__ == '__main__':
    test_parser()

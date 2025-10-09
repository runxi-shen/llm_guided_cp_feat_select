"""
Improved Iterative Feature Refinement for xRFM

Combines:
- Pre-computed correlation matrix (performance optimization)
- Biological validation rules (Phase 1)
- LLM-guided interpretability ranking
- Warning system for invalid-but-necessary features

Workflow:
1. Train xRFM on all features → Extract AGOP scores
2. Filter features with AGOP > threshold
3. For each feature (ranked by AGOP):
   a. Biological validation
   b. Find correlated alternatives
   c. LLM ranking of alternatives
   d. Decide: KEEP, REPLACE, or KEEP_WITH_WARNING
4. Final pruning to target feature count

Usage:
    python 4_improved_iterative_refinement.py \
        --data-path data/interim/large_files/ccm2/processed_data.parquet \
        --output-dir data/processed/feature_refinement \
        --max-rounds 3 \
        --min-features 50
"""

import os
import sys
import argparse
import json
import time
import warnings
from pathlib import Path
from typing import List, Dict, Tuple, Optional
from dataclasses import dataclass, asdict
from enum import Enum
import numpy as np
import pandas as pd
import torch
from scipy.stats import pearsonr
import anthropic
from tqdm import tqdm
from dotenv import load_dotenv

# Suppress warnings
warnings.filterwarnings('ignore', category=pd.errors.PerformanceWarning)
warnings.filterwarnings('ignore', message='Using floating point y with a classification metric')
warnings.filterwarnings('ignore', category=UserWarning)

load_dotenv()

# Import utilities
from utils import find_feat_cols, find_meta_cols, xrfm_classifier

# Import biological validation
sys.path.append(str(Path(__file__).parent / "llm_guided"))
from biological_rules import BiologicalValidator, ValidationStatus
from feature_parser import parse_feature_name


# ==================== Data Structures ====================

class FeatureDecisionStatus(Enum):
    """Status of feature decision."""
    VALID = "VALID"                          # Valid + best alternative
    IMPROVED = "IMPROVED"                    # Valid → more interpretable valid
    FIXED = "FIXED"                          # Invalid → valid alternative
    BEST_EFFORT = "BEST_EFFORT"              # Invalid → better invalid (or small perf drop)
    INVALID_WARNING = "INVALID_WARNING"      # Invalid, no good alternative, keep for performance
    REMOVED = "REMOVED"                      # Pruned in final stage


class FeatureAction(Enum):
    """Action taken on feature."""
    KEEP = "KEEP"
    REPLACE = "REPLACE"
    REMOVE = "REMOVE"


@dataclass
class FeatureDecision:
    """Decision made about a feature."""
    feature: str
    status: FeatureDecisionStatus
    action: FeatureAction
    replacement: Optional[str] = None
    agop_before: float = 0.0
    agop_after: float = 0.0
    biological_validation: str = "UNKNOWN"  # VALID, SUSPICIOUS, INVALID
    validation_reason: str = ""
    llm_ranking: Optional[List[str]] = None
    explanation_feature: Optional[str] = None  # Most corr. valid feature for context
    num_alternatives: int = 0

    def to_dict(self):
        """Convert to dictionary for JSON serialization."""
        d = asdict(self)
        d['status'] = self.status.value
        d['action'] = self.action.value
        return d


# ==================== Performance Thresholds ====================

class PerformanceThresholds:
    """Performance drop thresholds for replacement decisions."""
    SAFE = 0.7          # <30% drop - safe to replace
    ACCEPTABLE = 0.5    # 30-50% drop - replace if invalid
    SEVERE = 0.0        # >50% drop - keep with warning


# ==================== Correlation Matrix ====================

def precompute_correlation_matrix(
    data_df: pd.DataFrame,
    features: List[str]
) -> pd.DataFrame:
    """
    Precompute correlation matrix once for all features.

    Args:
        data_df: Full data with all features
        features: List of feature names to compute correlations for

    Returns:
        Correlation matrix (absolute values)
    """
    print(f"Precomputing correlation matrix for {len(features)} features...")
    corr_matrix = data_df[features].corr(method='pearson').abs()
    corr_matrix = corr_matrix.fillna(0)
    corr_matrix = corr_matrix.replace([np.inf, -np.inf], 0)
    print(f"✓ Correlation matrix ready: {corr_matrix.shape}")
    return corr_matrix


def find_correlated_features(
    feature: str,
    corr_matrix: pd.DataFrame,
    threshold: float = 0.9,
    exclude: Optional[List[str]] = None
) -> List[str]:
    """
    Fast lookup of correlated features using pre-computed matrix.

    Args:
        feature: Feature to find correlations for
        corr_matrix: Pre-computed correlation matrix
        threshold: Correlation threshold
        exclude: Features to exclude from results

    Returns:
        List of correlated features (excluding input feature)
    """
    if feature not in corr_matrix.columns:
        return []

    exclude = exclude or []
    correlated_mask = corr_matrix[feature] > threshold
    correlated = corr_matrix[feature][correlated_mask].index.tolist()

    # Remove self and excluded features
    correlated = [f for f in correlated if f != feature and f not in exclude]
    return correlated


# ==================== LLM Ranking ====================

def llm_rank_cluster(
    cluster: List[str],
    agop_scores: Dict[str, float],
    llm_client: anthropic.Anthropic,
    corr_threshold: float = 0.9,
    max_retries: int = 3
) -> List[str]:
    """
    Rank features using LLM with strict JSON schema enforcement.

    Args:
        cluster: List of correlated features to rank
        agop_scores: AGOP importance scores
        llm_client: Anthropic API client
        corr_threshold: Correlation threshold (for context)
        max_retries: Number of retries on failure

    Returns:
        Features ranked from most to least informative
    """
    # Limit cluster size for performance
    MAX_CLUSTER_SIZE = 10
    if len(cluster) > MAX_CLUSTER_SIZE:
        cluster = sorted(cluster, key=lambda f: agop_scores.get(f, 0), reverse=True)[:MAX_CLUSTER_SIZE]

    # Create safe mapping
    feature_mapping = {f"F{i}": feat for i, feat in enumerate(cluster)}

    # Build feature list
    feature_list = []
    for safe_id, feat in feature_mapping.items():
        clean_feat = feat.replace('"', '').replace("'", '').replace('\\', '')
        agop = agop_scores.get(feat, 0)
        feature_list.append(f"{safe_id}: {clean_feat} [AGOP={agop:.3f}]")

    prompt = f"""Rank these {len(cluster)} correlated CellProfiler features by biological information content.

Features (Pearson r > {corr_threshold}):
{chr(10).join(feature_list)}

Ranking Criteria (priority order):
1. Spatial specificity: Edge/Center/Border > Whole compartment
2. Measurement precision: Masked regions > General
3. Biological interpretability: Clear biological meaning preferred
4. Phenotype detection value: Useful for distinguishing cell states

Return ONLY a JSON array of IDs in rank order (best first):
["F0", "F1", "F2", ...]

No explanations. Pure JSON array only."""

    for attempt in range(max_retries):
        try:
            response = llm_client.messages.create(
                model="claude-3-7-sonnet-latest",
                max_tokens=1000,
                temperature=0,
                messages=[{"role": "user", "content": prompt}]
            )

            text = response.content[0].text.strip()

            # Remove markdown
            if "```" in text:
                text = text.split("```")[1]
                if text.startswith("json"):
                    text = text[4:]
                text = text.strip()

            # Parse JSON
            if text.startswith("{"):
                result = json.loads(text)
                ranked_ids = list(result.values())[0] if result else []
            else:
                ranked_ids = json.loads(text)

            # Validate
            if not isinstance(ranked_ids, list):
                raise ValueError(f"Expected list, got {type(ranked_ids)}")

            # Map back to feature names
            ranked_features = []
            for rid in ranked_ids:
                if rid in feature_mapping:
                    ranked_features.append(feature_mapping[rid])
                else:
                    raise ValueError(f"Unknown ID: {rid}")

            if len(ranked_features) != len(cluster):
                raise ValueError(f"Got {len(ranked_features)} features, expected {len(cluster)}")

            return ranked_features

        except anthropic.RateLimitError:
            wait_time = 2 ** attempt
            if attempt < max_retries - 1:
                print(f"  ⏳ Rate limit. Waiting {wait_time}s...")
                time.sleep(wait_time)
            else:
                print(f"  ⚠ Rate limit exceeded. Falling back to AGOP ranking.")
                return sorted(cluster, key=lambda f: agop_scores.get(f, 0), reverse=True)

        except (json.JSONDecodeError, ValueError, KeyError) as e:
            if attempt == 0:
                print(f"  ⚠ Parse error: {e}")
            if attempt < max_retries - 1:
                time.sleep(1)
            else:
                print(f"  ⚠ LLM ranking failed. Falling back to AGOP ranking.")
                return sorted(cluster, key=lambda f: agop_scores.get(f, 0), reverse=True)

        except Exception as e:
            print(f"  ⚠ Unexpected error: {type(e).__name__}: {e}")
            if attempt < max_retries - 1:
                time.sleep(1)
            else:
                return sorted(cluster, key=lambda f: agop_scores.get(f, 0), reverse=True)

    return sorted(cluster, key=lambda f: agop_scores.get(f, 0), reverse=True)


# ==================== Feature Validation ====================

def find_best_explanation_feature(
    invalid_feature: str,
    all_features: List[str],
    corr_matrix: pd.DataFrame,
    validator: BiologicalValidator,
    min_corr: float = 0.7
) -> Optional[str]:
    """
    Find the most correlated VALID feature to explain an invalid feature.

    Args:
        invalid_feature: The invalid feature needing explanation
        all_features: All available features
        corr_matrix: Pre-computed correlation matrix
        validator: Biological validator
        min_corr: Minimum correlation to consider

    Returns:
        Best valid correlated feature, or None
    """
    if invalid_feature not in corr_matrix.columns:
        return None

    # Get correlations
    correlations = corr_matrix[invalid_feature]

    # Filter by threshold and sort
    candidates = correlations[correlations >= min_corr].sort_values(ascending=False)

    # Find first valid feature
    for feat, corr_val in candidates.items():
        if feat == invalid_feature:
            continue

        parsed = parse_feature_name(feat)
        if parsed:
            result = validator.validate_feature(parsed)
            if result.status == ValidationStatus.VALID:
                return feat

    return None


def validate_and_decide_feature(
    feature: str,
    agop_scores: Dict[str, float],
    all_available_features: List[str],
    corr_matrix: pd.DataFrame,
    validator: BiologicalValidator,
    llm_client: anthropic.Anthropic,
    corr_threshold: float = 0.9,
    strict_mode: bool = False
) -> FeatureDecision:
    """
    Validate a feature and decide whether to keep, replace, or warn.

    Core logic:
    1. Biological validation
    2. Find correlated alternatives
    3. LLM ranking
    4. Decision based on validation + performance

    Args:
        feature: Feature to validate
        agop_scores: AGOP importance scores
        all_available_features: Full feature pool
        corr_matrix: Pre-computed correlation matrix
        validator: Biological validator
        llm_client: LLM client
        corr_threshold: Correlation threshold
        strict_mode: If True, remove all invalid features (no warnings)

    Returns:
        FeatureDecision with status, action, and details
    """
    feat_agop = agop_scores.get(feature, 0)

    # Step 1: Biological validation
    parsed = parse_feature_name(feature)
    if parsed:
        val_result = validator.validate_feature(parsed)
        is_valid = val_result.status == ValidationStatus.VALID
        is_suspicious = val_result.status == ValidationStatus.SUSPICIOUS
        validation_reason = val_result.reason
        validation_status = val_result.status.value
    else:
        # Cannot parse - assume valid (metadata)
        is_valid = True
        is_suspicious = False
        validation_reason = "Cannot parse - assumed valid"
        validation_status = "VALID"

    # Step 2: Find correlated alternatives
    correlated = find_correlated_features(feature, corr_matrix, corr_threshold)

    if len(correlated) == 0:
        # No alternatives
        if is_valid or is_suspicious:
            return FeatureDecision(
                feature=feature,
                status=FeatureDecisionStatus.VALID,
                action=FeatureAction.KEEP,
                agop_before=feat_agop,
                agop_after=feat_agop,
                biological_validation=validation_status,
                validation_reason=validation_reason,
                num_alternatives=0
            )
        else:
            # Invalid but no alternatives
            if strict_mode:
                # Strict mode: remove invalid features
                return FeatureDecision(
                    feature=feature,
                    status=FeatureDecisionStatus.REMOVED,
                    action=FeatureAction.REMOVE,
                    agop_before=feat_agop,
                    agop_after=0.0,
                    biological_validation=validation_status,
                    validation_reason=f"{validation_reason}; Removed in strict mode",
                    num_alternatives=0
                )
            else:
                # Permissive mode: keep with warning
                return FeatureDecision(
                    feature=feature,
                    status=FeatureDecisionStatus.INVALID_WARNING,
                    action=FeatureAction.KEEP,
                    agop_before=feat_agop,
                    agop_after=feat_agop,
                    biological_validation=validation_status,
                    validation_reason=validation_reason,
                    explanation_feature=find_best_explanation_feature(
                        feature, all_available_features, corr_matrix, validator, min_corr=0.7
                    ),
                    num_alternatives=0
                )

    # Step 3: LLM ranking
    cluster = [feature] + correlated
    llm_ranked = llm_rank_cluster(cluster, agop_scores, llm_client, corr_threshold)
    best_alternative = llm_ranked[0]

    # Step 4: Decision logic
    if best_alternative == feature:
        # Current feature is best
        if is_valid or is_suspicious:
            return FeatureDecision(
                feature=feature,
                status=FeatureDecisionStatus.VALID,
                action=FeatureAction.KEEP,
                agop_before=feat_agop,
                agop_after=feat_agop,
                biological_validation=validation_status,
                validation_reason=validation_reason,
                llm_ranking=llm_ranked,
                num_alternatives=len(correlated)
            )
        else:
            # Invalid but LLM says it's best
            if strict_mode:
                # Strict mode: remove invalid features
                return FeatureDecision(
                    feature=feature,
                    status=FeatureDecisionStatus.REMOVED,
                    action=FeatureAction.REMOVE,
                    agop_before=feat_agop,
                    agop_after=0.0,
                    biological_validation=validation_status,
                    validation_reason=f"{validation_reason}; Removed in strict mode",
                    llm_ranking=llm_ranked,
                    num_alternatives=len(correlated)
                )
            else:
                # Permissive mode: keep with warning
                return FeatureDecision(
                    feature=feature,
                    status=FeatureDecisionStatus.INVALID_WARNING,
                    action=FeatureAction.KEEP,
                    agop_before=feat_agop,
                    agop_after=feat_agop,
                    biological_validation=validation_status,
                    validation_reason=validation_reason,
                    llm_ranking=llm_ranked,
                    explanation_feature=find_best_explanation_feature(
                        feature, all_available_features, corr_matrix, validator, min_corr=0.7
                    ),
                    num_alternatives=len(correlated)
                )

    # Alternative is better - check performance
    alt_agop = agop_scores.get(best_alternative, 0)

    # Validate alternative
    alt_parsed = parse_feature_name(best_alternative)
    if alt_parsed:
        alt_val_result = validator.validate_feature(alt_parsed)
        alt_is_valid = alt_val_result.status == ValidationStatus.VALID
        alt_validation_status = alt_val_result.status.value
    else:
        alt_is_valid = True
        alt_validation_status = "VALID"

    # Performance-aware replacement
    if is_valid or is_suspicious:
        # Current is valid
        if alt_agop >= feat_agop * PerformanceThresholds.SAFE:
            # Safe replacement
            return FeatureDecision(
                feature=feature,
                status=FeatureDecisionStatus.IMPROVED,
                action=FeatureAction.REPLACE,
                replacement=best_alternative,
                agop_before=feat_agop,
                agop_after=alt_agop,
                biological_validation=validation_status,
                validation_reason=validation_reason,
                llm_ranking=llm_ranked,
                num_alternatives=len(correlated)
            )
        else:
            # Too much performance drop
            return FeatureDecision(
                feature=feature,
                status=FeatureDecisionStatus.VALID,
                action=FeatureAction.KEEP,
                agop_before=feat_agop,
                agop_after=feat_agop,
                biological_validation=validation_status,
                validation_reason=f"{validation_reason}; Alternative would drop performance >30%",
                llm_ranking=llm_ranked,
                num_alternatives=len(correlated)
            )
    else:
        # Current is invalid
        if alt_is_valid and alt_agop >= feat_agop * PerformanceThresholds.SAFE:
            # Fixed with valid alternative
            return FeatureDecision(
                feature=feature,
                status=FeatureDecisionStatus.FIXED,
                action=FeatureAction.REPLACE,
                replacement=best_alternative,
                agop_before=feat_agop,
                agop_after=alt_agop,
                biological_validation=validation_status,
                validation_reason=validation_reason,
                llm_ranking=llm_ranked,
                num_alternatives=len(correlated)
            )
        elif alt_agop >= feat_agop * PerformanceThresholds.ACCEPTABLE:
            # Acceptable replacement (even if not perfectly valid)
            return FeatureDecision(
                feature=feature,
                status=FeatureDecisionStatus.BEST_EFFORT,
                action=FeatureAction.REPLACE,
                replacement=best_alternative,
                agop_before=feat_agop,
                agop_after=alt_agop,
                biological_validation=validation_status,
                validation_reason=validation_reason,
                llm_ranking=llm_ranked,
                num_alternatives=len(correlated)
            )
        else:
            # Severe performance drop
            if strict_mode:
                # Strict mode: remove invalid features even if performance drops
                return FeatureDecision(
                    feature=feature,
                    status=FeatureDecisionStatus.REMOVED,
                    action=FeatureAction.REMOVE,
                    agop_before=feat_agop,
                    agop_after=0.0,
                    biological_validation=validation_status,
                    validation_reason=f"{validation_reason}; Removed in strict mode (alternatives drop >50%)",
                    llm_ranking=llm_ranked,
                    num_alternatives=len(correlated)
                )
            else:
                # Permissive mode: keep with warning
                return FeatureDecision(
                    feature=feature,
                    status=FeatureDecisionStatus.INVALID_WARNING,
                    action=FeatureAction.KEEP,
                    agop_before=feat_agop,
                    agop_after=feat_agop,
                    biological_validation=validation_status,
                    validation_reason=f"{validation_reason}; All alternatives drop performance >50%",
                    llm_ranking=llm_ranked,
                    explanation_feature=find_best_explanation_feature(
                        feature, all_available_features, corr_matrix, validator, min_corr=0.7
                    ),
                    num_alternatives=len(correlated)
                )


# ==================== Main Workflow ====================

def train_xrfm_with_agop(
    df_train: pd.DataFrame,
    df_test: pd.DataFrame,
    target: str = "Label",
    verbose: bool = True
) -> Tuple[pd.Series, Dict[str, float]]:
    """Train xRFM and extract AGOP scores."""
    if verbose:
        print(f"Training xRFM on {len(find_feat_cols(df_train))} features, {len(df_train)} samples...")

    # Suppress xRFM output
    import io
    import contextlib

    if not verbose:
        # Redirect stdout and stderr to suppress output
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            feat_importances, classifier_df, pred_df = xrfm_classifier(
                df_train, df_test, target=target, shuffle=False, adaptive_reg=True
            )
    else:
        feat_importances, classifier_df, pred_df = xrfm_classifier(
            df_train, df_test, target=target, shuffle=False, adaptive_reg=True
        )

    return feat_importances, feat_importances.to_dict()


def filter_top_features(
    features: List[str],
    agop_scores: Dict[str, float],
    threshold: float = 0.01
) -> List[str]:
    """Filter features by AGOP threshold and sort by importance."""
    filtered = [f for f in features if agop_scores.get(f, 0) > threshold]
    filtered.sort(key=lambda f: agop_scores.get(f, 0), reverse=True)
    print(f"Filtered: {len(features)} → {len(filtered)} features (AGOP > {threshold})")
    return filtered


def iterative_feature_refinement(
    df_train: pd.DataFrame,
    df_test: pd.DataFrame,
    llm_client: anthropic.Anthropic,
    validator: BiologicalValidator,
    max_rounds: int = 3,
    reduction_rate: float = 0.8,
    min_features: int = 50,
    corr_threshold: float = 0.9,
    agop_threshold: float = 0.01,
    target: str = "Label",
    verbose: bool = False,
    strict_mode: bool = False
) -> Tuple[List[str], pd.DataFrame, List[FeatureDecision]]:
    """
    Iteratively refine features with validation and LLM guidance.

    Args:
        df_train: Training data with ALL original features
        df_test: Test data with ALL original features
        llm_client: Anthropic API client
        validator: Biological validator
        max_rounds: Maximum refinement rounds
        reduction_rate: Fraction to keep each round
        min_features: Minimum features to retain
        corr_threshold: Correlation threshold for alternatives
        agop_threshold: AGOP threshold for initial filtering
        target: Label column name
        verbose: Print detailed progress
        strict_mode: If True, remove all invalid features (no warnings)

    Returns:
        (final_features, history_summary, all_decisions)
    """
    all_original_features = find_feat_cols(df_train)
    current_features = all_original_features.copy()
    history = []
    all_decisions = []

    print(f"\n{'='*80}")
    print(f"ITERATIVE FEATURE REFINEMENT")
    print(f"{'='*80}")
    print(f"Starting features: {len(current_features)}")
    print(f"Max rounds: {max_rounds}, Reduction rate: {reduction_rate}, Min features: {min_features}\n")

    # Pre-compute correlation matrix for ALL features (only once)
    corr_matrix = precompute_correlation_matrix(df_train, all_original_features)

    for round_num in range(max_rounds):
        print(f"\n{'='*80}")
        print(f"ROUND {round_num + 1}/{max_rounds}")
        print(f"{'='*80}")

        # Prepare data with current features
        meta_cols = find_meta_cols(df_train)
        df_train_round = df_train[meta_cols + current_features].copy()
        df_test_round = df_test[meta_cols + current_features].copy()

        # Train xRFM and get AGOP scores
        feat_importances, agop_scores = train_xrfm_with_agop(
            df_train_round, df_test_round, target=target, verbose=verbose
        )

        # Filter by AGOP threshold
        filtered_features = filter_top_features(current_features, agop_scores, agop_threshold)

        if len(filtered_features) == 0:
            print(f"⚠ No features above AGOP threshold {agop_threshold}. Stopping.")
            break

        # Validate and decide for each feature (top-down by AGOP)
        print(f"\nValidating {len(filtered_features)} features...")
        round_decisions = []

        for feat in tqdm(filtered_features, desc="Processing features"):
            decision = validate_and_decide_feature(
                feature=feat,
                agop_scores=agop_scores,
                all_available_features=all_original_features,
                corr_matrix=corr_matrix,
                validator=validator,
                llm_client=llm_client,
                corr_threshold=corr_threshold,
                strict_mode=strict_mode
            )
            round_decisions.append(decision)

        # Apply decisions
        working_features = []
        replacements_made = 0
        warnings_issued = 0
        removed_count = 0

        for decision in round_decisions:
            if decision.action == FeatureAction.REPLACE:
                working_features.append(decision.replacement)
                replacements_made += 1
            elif decision.action == FeatureAction.REMOVE:
                # Skip removed features - don't add to working_features
                removed_count += 1
            else:  # KEEP
                working_features.append(decision.feature)
                if decision.status == FeatureDecisionStatus.INVALID_WARNING:
                    warnings_issued += 1

        # Remove duplicates (in case same replacement chosen multiple times)
        working_features = list(dict.fromkeys(working_features))

        print(f"\n{'='*60}")
        print(f"ROUND {round_num + 1} SUMMARY")
        print(f"{'='*60}")
        print(f"Replacements: {replacements_made}")
        print(f"Removed (strict mode): {removed_count}")
        print(f"Warnings: {warnings_issued}")
        print(f"Features after decisions: {len(working_features)}")

        # Calculate target feature count for pruning
        target_features = max(min_features, int(len(working_features) * reduction_rate))

        if len(working_features) <= min_features:
            print(f"\n✓ Reached minimum feature count ({min_features}). Stopping.")
            current_features = working_features
            all_decisions.extend(round_decisions)
            history.append({
                'round': round_num + 1,
                'features_before': len(filtered_features),
                'features_after': len(current_features),
                'replacements': replacements_made,
                'warnings': warnings_issued,
                'converged': True
            })
            break

        # Prune by priority: VALID > IMPROVED > FIXED > BEST_EFFORT > INVALID_WARNING
        status_priority = {
            FeatureDecisionStatus.VALID: 1,
            FeatureDecisionStatus.IMPROVED: 2,
            FeatureDecisionStatus.FIXED: 3,
            FeatureDecisionStatus.BEST_EFFORT: 4,
            FeatureDecisionStatus.INVALID_WARNING: 5
        }

        # Build feature -> decision map
        feat_to_decision = {}
        for dec in round_decisions:
            final_feat = dec.replacement if dec.action == FeatureAction.REPLACE else dec.feature
            if final_feat not in feat_to_decision:
                feat_to_decision[final_feat] = dec

        # Sort by priority then AGOP
        working_features.sort(
            key=lambda f: (
                status_priority.get(feat_to_decision.get(f).status, 10) if f in feat_to_decision else 10,
                -agop_scores.get(f, 0)
            )
        )

        # Keep top N
        refined_features = working_features[:target_features]

        print(f"Pruned: {len(working_features)} → {len(refined_features)} features")

        # Track history
        all_decisions.extend(round_decisions)
        history.append({
            'round': round_num + 1,
            'features_before': len(filtered_features),
            'features_after': len(refined_features),
            'replacements': replacements_made,
            'warnings': warnings_issued,
            'converged': set(refined_features) == set(current_features)
        })

        # Check convergence
        if set(refined_features) == set(current_features):
            print(f"\n✓ Converged at round {round_num + 1}: No features changed")
            break

        current_features = refined_features

    history_df = pd.DataFrame(history)

    print(f"\n{'='*80}")
    print(f"REFINEMENT COMPLETE")
    print(f"{'='*80}")
    print(f"Final features: {len(current_features)}")
    print(f"\nStatus Distribution:")
    status_counts = {}
    for dec in all_decisions:
        if dec.replacement and dec.replacement in current_features:
            status_counts[dec.status.value] = status_counts.get(dec.status.value, 0) + 1
        elif dec.feature in current_features:
            status_counts[dec.status.value] = status_counts.get(dec.status.value, 0) + 1

    for status, count in sorted(status_counts.items()):
        print(f"  {status}: {count}")

    print(f"\nHistory:")
    print(history_df)

    return current_features, history_df, all_decisions


# ==================== Main Entry Point ====================

def main():
    parser = argparse.ArgumentParser(
        description="Improved iterative feature refinement with validation"
    )
    parser.add_argument(
        "--data-path",
        type=str,
        required=True,
        help="Path to input data (CSV or Parquet)"
    )
    parser.add_argument(
        "--output-dir",
        type=str,
        default="data/processed/feature_refinement",
        help="Directory to save results"
    )
    parser.add_argument(
        "--config-path",
        type=str,
        default="data/processed/llm_configs/compartment_rules.yaml",
        help="Path to biological rules config"
    )
    parser.add_argument(
        "--max-rounds",
        type=int,
        default=3,
        help="Maximum refinement rounds"
    )
    parser.add_argument(
        "--reduction-rate",
        type=float,
        default=0.8,
        help="Feature retention rate per round (0.8 = keep 80%%)"
    )
    parser.add_argument(
        "--min-features",
        type=int,
        default=50,
        help="Minimum features to retain"
    )
    parser.add_argument(
        "--corr-threshold",
        type=float,
        default=0.85,
        help="Correlation threshold for finding alternatives"
    )
    parser.add_argument(
        "--agop-threshold",
        type=float,
        default=0.01,
        help="AGOP threshold for initial filtering"
    )
    parser.add_argument(
        "--no-go",
        action="store_true",
        help="Disable Gene Ontology validation (faster)"
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable verbose output (xRFM training details)"
    )
    parser.add_argument(
        "--strict-mode",
        action="store_true",
        help="Remove all invalid features (no warnings). Default: keep invalid features with warnings."
    )

    args = parser.parse_args()

    # Check API key
    api_key = os.getenv("ANTHROPIC_API_KEY")
    if not api_key:
        print("Error: Set ANTHROPIC_API_KEY environment variable")
        sys.exit(1)

    # Initialize clients
    llm_client = anthropic.Anthropic(api_key=api_key)

    # Initialize validator
    config_path = Path(args.config_path)
    if not config_path.exists():
        print(f"Error: Config file not found: {config_path}")
        sys.exit(1)

    validator = BiologicalValidator(str(config_path), use_go=not args.no_go)

    # Load data
    print(f"Loading data from {args.data_path}...")
    if args.data_path.endswith('.parquet'):
        df = pd.read_parquet(args.data_path)
    else:
        df = pd.read_csv(args.data_path)

    # Create labels (avoid fragmentation warning)
    labels = df["Metadata_gene_allele"].apply(lambda x: 0 if "_" in x else 1)
    df = df.copy()
    df["Label"] = labels

    # Train/test split
    from sklearn.model_selection import train_test_split
    df_train, df_test = train_test_split(df, test_size=0.2, random_state=42)

    # Run refinement
    refined_features, history_df, all_decisions = iterative_feature_refinement(
        df_train=df_train,
        df_test=df_test,
        llm_client=llm_client,
        validator=validator,
        max_rounds=args.max_rounds,
        reduction_rate=args.reduction_rate,
        min_features=args.min_features,
        corr_threshold=args.corr_threshold,
        agop_threshold=args.agop_threshold,
        verbose=args.verbose,
        strict_mode=args.strict_mode
    )

    # Save results
    os.makedirs(args.output_dir, exist_ok=True)

    # Refined features list
    refined_features_path = os.path.join(args.output_dir, "refined_features.json")
    with open(refined_features_path, 'w') as f:
        json.dump({
            'features': refined_features,
            'count': len(refined_features),
            'rounds': len(history_df)
        }, f, indent=2)

    # History summary
    history_path = os.path.join(args.output_dir, "refinement_history.csv")
    history_df.to_csv(history_path, index=False)

    # Detailed decisions
    decisions_path = os.path.join(args.output_dir, "feature_decisions.json")
    with open(decisions_path, 'w') as f:
        json.dump([d.to_dict() for d in all_decisions], f, indent=2)

    # Decisions as CSV for easy review
    decisions_df = pd.DataFrame([d.to_dict() for d in all_decisions])
    decisions_csv_path = os.path.join(args.output_dir, "feature_decisions.csv")
    decisions_df.to_csv(decisions_csv_path, index=False)

    # Summary report
    report_path = os.path.join(args.output_dir, "summary_report.txt")
    with open(report_path, 'w') as f:
        f.write("="*80 + "\n")
        f.write("FEATURE REFINEMENT SUMMARY REPORT\n")
        f.write("="*80 + "\n\n")

        f.write(f"Input data: {args.data_path}\n")
        f.write(f"Output directory: {args.output_dir}\n\n")

        f.write(f"Final features: {len(refined_features)}\n")
        f.write(f"Rounds completed: {len(history_df)}\n\n")

        f.write("Status Distribution (final features):\n")
        status_counts = {}
        for dec in all_decisions:
            if dec.replacement and dec.replacement in refined_features:
                status_counts[dec.status.value] = status_counts.get(dec.status.value, 0) + 1
            elif dec.feature in refined_features:
                status_counts[dec.status.value] = status_counts.get(dec.status.value, 0) + 1

        for status, count in sorted(status_counts.items()):
            f.write(f"  {status}: {count}\n")

        f.write("\n" + "="*80 + "\n")
        f.write("History:\n")
        f.write("="*80 + "\n")
        f.write(history_df.to_string())

        f.write("\n\n" + "="*80 + "\n")
        f.write("Warnings (INVALID_WARNING features):\n")
        f.write("="*80 + "\n")

        warnings = [d for d in all_decisions
                   if d.status == FeatureDecisionStatus.INVALID_WARNING
                   and (d.feature in refined_features or (d.replacement and d.replacement in refined_features))]

        if warnings:
            for w in warnings:
                f.write(f"\n⚠ {w.feature}\n")
                f.write(f"  Validation: {w.biological_validation}\n")
                f.write(f"  Reason: {w.validation_reason}\n")
                f.write(f"  AGOP: {w.agop_before:.4f}\n")
                if w.explanation_feature:
                    f.write(f"  Explanation feature: {w.explanation_feature}\n")
        else:
            f.write("\nNo warnings issued.\n")

    print(f"\n{'='*80}")
    print(f"RESULTS SAVED")
    print(f"{'='*80}")
    print(f"  Refined features: {refined_features_path}")
    print(f"  History summary: {history_path}")
    print(f"  Detailed decisions (JSON): {decisions_path}")
    print(f"  Detailed decisions (CSV): {decisions_csv_path}")
    print(f"  Summary report: {report_path}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "pandas",
#     "polars",
# ]
# ///
"""
Extract representative sample from large CellProfiler CSV files.

This script:
1. Reads the first N rows of a CellProfiler CSV (streaming, memory-efficient)
2. Uses feature_parser.py to properly parse all feature names
3. Generates detailed feature analysis with compartment/channel/category breakdowns
4. Saves structured feature analysis to feature_names.txt
5. Saves a stratified sample of rows to sample_features.csv

Usage:
    pixi run python scripts/llm_guided/extract_sample.py --input data/interim/large_files/ccm2_V53I.csv --output data/interim
"""

import argparse
import pandas as pd
from pathlib import Path
from collections import defaultdict
import sys

# Import our feature parser
sys.path.append(str(Path(__file__).parent))
from feature_parser import parse_feature_name, analyze_features


def identify_metadata_columns(columns):
    """Identify metadata vs. feature columns."""
    metadata_cols = [col for col in columns if col.startswith('Metadata_')]
    feature_cols = [col for col in columns if not col.startswith('Metadata_')]
    return metadata_cols, feature_cols


def get_diverse_sample(df, metadata_cols, feature_cols, n_samples=100):
    """
    Get a diverse sample of rows, preserving variety in metadata if possible.

    Strategy:
    1. If there's a gene/allele column, stratify by it
    2. Otherwise, random sample
    """
    if len(df) <= n_samples:
        return df

    # Try to stratify by gene_allele if available
    stratify_col = None
    for col in metadata_cols:
        if 'allele' in col.lower() or 'gene' in col.lower():
            stratify_col = col
            break

    if stratify_col and df[stratify_col].nunique() > 1:
        # Stratified sampling
        sample_per_group = max(1, n_samples // df[stratify_col].nunique())
        sampled = df.groupby(stratify_col, group_keys=False).apply(
            lambda x: x.sample(min(len(x), sample_per_group), random_state=42)
        )
        # If we didn't get enough, fill with random samples
        if len(sampled) < n_samples:
            remaining = df[~df.index.isin(sampled.index)]
            additional = remaining.sample(min(n_samples - len(sampled), len(remaining)), random_state=42)
            sampled = pd.concat([sampled, additional])
        return sampled.head(n_samples)
    else:
        # Random sampling
        return df.sample(min(n_samples, len(df)), random_state=42)


def main():
    parser = argparse.ArgumentParser(
        description='Extract sample data from large CellProfiler CSV files'
    )
    parser.add_argument(
        '--input',
        type=str,
        required=True,
        help='Path to input CellProfiler CSV file'
    )
    parser.add_argument(
        '--output',
        type=str,
        required=True,
        help='Output directory for feature_names.txt and sample_features.csv'
    )
    parser.add_argument(
        '--nrows',
        type=int,
        default=1000,
        help='Number of rows to read from input file (default: 1000)'
    )
    parser.add_argument(
        '--sample-size',
        type=int,
        default=100,
        help='Number of rows to include in sample output (default: 100)'
    )

    args = parser.parse_args()

    # Validate paths
    input_path = Path(args.input)
    if not input_path.exists():
        print(f"Error: Input file not found: {input_path}", file=sys.stderr)
        sys.exit(1)

    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)

    print(f"Reading first {args.nrows} rows from {input_path}...")

    # Read first N rows efficiently
    try:
        df = pd.read_csv(input_path, nrows=args.nrows)
    except Exception as e:
        print(f"Error reading CSV file: {e}", file=sys.stderr)
        sys.exit(1)

    print(f"✓ Loaded {len(df)} rows with {len(df.columns)} columns")

    # Identify metadata and feature columns
    metadata_cols, feature_cols = identify_metadata_columns(df.columns)
    print(f"✓ Found {len(metadata_cols)} metadata columns and {len(feature_cols)} feature columns")

    # Analyze features using proper parser
    print("Analyzing features with feature parser...")
    analysis = analyze_features(feature_cols)
    print(f"✓ Analyzed {analysis['total_features']} features")

    # Group features by parsed components for better organization
    features_by_category = defaultdict(lambda: defaultdict(list))
    parsed_features = []

    for fname in feature_cols:
        parsed = parse_feature_name(fname)
        if parsed:
            parsed_features.append(parsed)
            # Group by compartment -> category -> channel
            key = f"{parsed.compartment}_{parsed.category}"
            if parsed.channel:
                key += f"_{parsed.channel}"
            features_by_category[parsed.compartment][key].append(parsed)

    # Save detailed feature analysis
    feature_names_path = output_dir / 'feature_names.txt'
    with open(feature_names_path, 'w') as f:
        f.write("=" * 80 + "\n")
        f.write("CellProfiler Feature Analysis\n")
        f.write("=" * 80 + "\n\n")

        f.write(f"Total features: {analysis['total_features']}\n")
        f.write(f"Metadata columns: {len(metadata_cols)}\n\n")

        # Summary statistics
        f.write("## Summary Statistics\n\n")
        f.write(f"Compartments: {', '.join(analysis['compartments'])}\n")
        f.write(f"Channels: {', '.join(analysis['channels']) if analysis['channels'] else 'None'}\n")
        f.write(f"Categories: {', '.join(analysis['categories'])}\n\n")

        f.write(f"Channel-specific features: {analysis['channel_specific_count']}\n")
        f.write(f"Morphological features: {analysis['morphological_count']}\n\n")

        # Breakdown by compartment
        f.write("### Features by Compartment\n")
        for comp, count in sorted(analysis['compartment_counts'].items()):
            f.write(f"  {comp}: {count} features\n")
        f.write("\n")

        # Breakdown by category
        f.write("### Features by Category\n")
        for cat, count in sorted(analysis['category_counts'].items(), key=lambda x: -x[1]):
            f.write(f"  {cat}: {count} features\n")
        f.write("\n")

        # Breakdown by channel
        if analysis['channel_counts']:
            f.write("### Features by Channel\n")
            for chan, count in sorted(analysis['channel_counts'].items(), key=lambda x: -x[1]):
                f.write(f"  {chan}: {count} features\n")
            f.write("\n")

        # Metadata columns
        f.write("=" * 80 + "\n")
        f.write("## Metadata Columns\n")
        f.write("=" * 80 + "\n\n")
        for col in sorted(metadata_cols):
            f.write(f"{col}\n")

        # Detailed feature breakdown by compartment
        f.write("\n" + "=" * 80 + "\n")
        f.write("## Detailed Feature Breakdown\n")
        f.write("=" * 80 + "\n\n")

        for compartment in sorted(features_by_category.keys()):
            f.write(f"\n### {compartment} Compartment\n\n")

            comp_features = features_by_category[compartment]

            for pattern_key in sorted(comp_features.keys()):
                features = comp_features[pattern_key]

                # Extract pattern info from first feature
                first = features[0]
                if first.channel:
                    pattern_name = f"{first.category} ({first.channel})"
                else:
                    pattern_name = first.category

                f.write(f"#### {pattern_name} — {len(features)} features\n\n")

                # Show first 5 examples
                for feat in features[:5]:
                    f.write(f"  • {feat.raw_name}\n")
                    if feat.measurement:
                        f.write(f"      Measurement: {feat.measurement}\n")
                    if feat.specifiers:
                        f.write(f"      Specifiers: {', '.join(feat.specifiers)}\n")

                if len(features) > 5:
                    f.write(f"  ... and {len(features) - 5} more\n")
                f.write("\n")

        # Complete alphabetical list
        f.write("\n" + "=" * 80 + "\n")
        f.write("## Complete Feature List (Alphabetical)\n")
        f.write("=" * 80 + "\n\n")
        for feat in sorted(feature_cols):
            f.write(f"{feat}\n")

    print(f"✓ Saved detailed feature analysis to {feature_names_path}")

    # Create diverse sample
    print(f"Creating sample of {args.sample_size} rows...")
    sample_df = get_diverse_sample(df, metadata_cols, feature_cols, args.sample_size)

    # Save sample
    sample_path = output_dir / 'sample_features.csv'
    sample_df.to_csv(sample_path, index=False)
    print(f"✓ Saved {len(sample_df)} sample rows to {sample_path}")

    # Print summary statistics
    print("\n" + "=" * 80)
    print("=== Summary ===")
    print("=" * 80)
    print(f"\nTotal columns: {len(df.columns)}")
    print(f"  - Metadata: {len(metadata_cols)}")
    print(f"  - Features: {len(feature_cols)}")
    print(f"\nCompartments: {', '.join(analysis['compartments'])}")
    print(f"Channels: {', '.join(analysis['channels']) if analysis['channels'] else 'None'}")
    print(f"Categories: {', '.join(analysis['categories'])}")
    print(f"\nChannel-specific: {analysis['channel_specific_count']} features")
    print(f"Morphological: {analysis['morphological_count']} features")
    print(f"Sample size: {len(sample_df)} rows")

    # Show top categories by count
    print("\nTop categories by count:")
    for cat, count in sorted(analysis['category_counts'].items(), key=lambda x: -x[1])[:10]:
        print(f"  {cat}: {count} features")

    # Show channel distribution
    if analysis['channel_counts']:
        print("\nChannel distribution:")
        for chan, count in sorted(analysis['channel_counts'].items(), key=lambda x: -x[1]):
            print(f"  {chan}: {count} features")

    print("\n✓ Done!")


if __name__ == '__main__':
    main()

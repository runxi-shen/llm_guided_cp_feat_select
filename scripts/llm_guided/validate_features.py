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
CellProfiler Feature Validation CLI

Command-line tool to validate Cell

Profiler features for biological sensibility.

Usage:
    pixi run python scripts/llm_guided/validate_features.py \\
        --input data/interim/sample_features.csv \\
        --output data/processed/validation_report.csv \\
        --config data/processed/llm_configs/compartment_rules.yaml

    # With custom settings
    pixi run python scripts/llm_guided/validate_features.py \\
        --input data/interim/sample_features.csv \\
        --output results/validation.csv \\
        --no-go \\
        --filter-invalid
"""

import argparse
import pandas as pd
from pathlib import Path
import sys

# Add parent directory to path
sys.path.append(str(Path(__file__).parent))

from biological_rules import BiologicalValidator, validate_feature_set, ValidationStatus


def main():
    parser = argparse.ArgumentParser(
        description='Validate CellProfiler features for biological sensibility',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Basic validation
  %(prog)s --input data/sample.csv --output results/validation.csv

  # Without GO validation (faster, rule-based only)
  %(prog)s --input data/sample.csv --output results/validation.csv --no-go

  # Filter out invalid features
  %(prog)s --input data/sample.csv --output results/valid_features.csv --filter-invalid

  # Generate HTML report
  %(prog)s --input data/sample.csv --output results/validation.csv --html-report
        """
    )

    parser.add_argument(
        '--input', '-i',
        type=str,
        required=True,
        help='Input CSV file with CellProfiler features'
    )

    parser.add_argument(
        '--output', '-o',
        type=str,
        required=True,
        help='Output CSV file for validation results'
    )

    parser.add_argument(
        '--config', '-c',
        type=str,
        default=None,
        help='Path to compartment_rules.yaml (default: auto-detect)'
    )

    parser.add_argument(
        '--no-go',
        action='store_true',
        help='Disable Gene Ontology validation (faster, rule-based only)'
    )

    parser.add_argument(
        '--filter-invalid',
        action='store_true',
        help='Output only valid features (filters out invalid/suspicious)'
    )

    parser.add_argument(
        '--html-report',
        action='store_true',
        help='Generate HTML validation report'
    )

    parser.add_argument(
        '--summary-only',
        action='store_true',
        help='Print summary statistics only (no detailed output)'
    )

    args = parser.parse_args()

    # Validate input file
    input_path = Path(args.input)
    if not input_path.exists():
        print(f"Error: Input file not found: {input_path}", file=sys.stderr)
        sys.exit(1)

    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    # Auto-detect config if not provided
    if args.config is None:
        # Default config location
        default_config = Path(__file__).parent.parent.parent / "data" / "processed" / "llm_configs" / "compartment_rules.yaml"
        if default_config.exists():
            config_path = default_config
        else:
            print(f"Error: Config file not found. Specify with --config", file=sys.stderr)
            sys.exit(1)
    else:
        config_path = Path(args.config)
        if not config_path.exists():
            print(f"Error: Config file not found: {config_path}", file=sys.stderr)
            sys.exit(1)

    print("=" * 80)
    print("CellProfiler Feature Validation")
    print("=" * 80)
    print(f"Input: {input_path}")
    print(f"Output: {output_path}")
    print(f"Config: {config_path}")
    print(f"GO validation: {'disabled' if args.no_go else 'enabled'}")
    print()

    # Load input data
    print(f"Loading features from {input_path}...")
    try:
        df = pd.read_csv(input_path, nrows=1)  # Just read header
        feature_cols = [col for col in df.columns if not col.startswith('Metadata_')]
        print(f"✓ Found {len(feature_cols)} feature columns\n")
    except Exception as e:
        print(f"Error reading input file: {e}", file=sys.stderr)
        sys.exit(1)

    # Initialize validator
    print("Initializing validator...")
    validator = BiologicalValidator(str(config_path), use_go=not args.no_go)
    print()

    # Validate features
    print("Validating features...")
    results_df = validate_feature_set(feature_cols, validator, show_progress=True)
    print()

    # Print summary
    print("=" * 80)
    print("Validation Summary")
    print("=" * 80)

    total = len(results_df)
    valid_count = len(results_df[results_df['validation_status'] == ValidationStatus.VALID.value])
    suspicious_count = len(results_df[results_df['validation_status'] == ValidationStatus.SUSPICIOUS.value])
    invalid_count = len(results_df[results_df['validation_status'] == ValidationStatus.INVALID.value])
    skipped_count = len(results_df[results_df['validation_status'] == ValidationStatus.SKIPPED.value])

    print(f"\nTotal features analyzed: {total}")
    print(f"  ✓ Valid: {valid_count} ({valid_count/total*100:.1f}%)")
    print(f"  ⚠ Suspicious: {suspicious_count} ({suspicious_count/total*100:.1f}%)")
    print(f"  ✗ Invalid: {invalid_count} ({invalid_count/total*100:.1f}%)")
    print(f"  - Skipped: {skipped_count} ({skipped_count/total*100:.1f}%)")

    # Breakdown by compartment
    print("\nBy compartment:")
    for compartment in ['Nuclei', 'Cytoplasm', 'Cells']:
        comp_df = results_df[results_df['compartment'] == compartment]
        if len(comp_df) > 0:
            comp_invalid = len(comp_df[comp_df['validation_status'] == ValidationStatus.INVALID.value])
            print(f"  {compartment}: {len(comp_df)} features, {comp_invalid} invalid")

    # Most common invalid features
    invalid_df = results_df[results_df['validation_status'] == ValidationStatus.INVALID.value]
    if len(invalid_df) > 0:
        print(f"\nMost common validation failures:")
        failure_reasons = invalid_df['reason'].value_counts().head(5)
        for reason, count in failure_reasons.items():
            print(f"  - {reason} ({count} features)")

    # Filter if requested
    if args.filter_invalid:
        print(f"\nFiltering to keep only VALID features...")
        results_df = results_df[results_df['validation_status'] == ValidationStatus.VALID.value]
        print(f"  Keeping {len(results_df)} valid features")

    # Save results
    print(f"\nSaving validation results to {output_path}...")
    results_df.to_csv(output_path, index=False)
    print(f"✓ Saved {len(results_df)} features")

    # Generate HTML report if requested
    if args.html_report:
        html_path = output_path.with_suffix('.html')
        print(f"\nGenerating HTML report to {html_path}...")
        generate_html_report(results_df, html_path)
        print(f"✓ HTML report saved")

    print("\n" + "=" * 80)
    print("Validation complete!")
    print("=" * 80)


def generate_html_report(df: pd.DataFrame, output_path: Path):
    """
    Generate an HTML validation report with visualizations.

    Args:
        df: Validation results DataFrame
        output_path: Path to save HTML file
    """
    # Count statistics
    status_counts = df['validation_status'].value_counts().to_dict()
    compartment_counts = df.groupby(['compartment', 'validation_status']).size().unstack(fill_value=0)

    html_content = f"""
<!DOCTYPE html>
<html>
<head>
    <meta charset="UTF-8">
    <title>CellProfiler Feature Validation Report</title>
    <style>
        body {{
            font-family: Arial, sans-serif;
            margin: 20px;
            background-color: #f5f5f5;
        }}
        .container {{
            max-width: 1200px;
            margin: 0 auto;
            background-color: white;
            padding: 30px;
            border-radius: 8px;
            box-shadow: 0 2px 4px rgba(0,0,0,0.1);
        }}
        h1 {{
            color: #333;
            border-bottom: 3px solid #4CAF50;
            padding-bottom: 10px;
        }}
        h2 {{
            color: #555;
            margin-top: 30px;
        }}
        .summary {{
            display: grid;
            grid-template-columns: repeat(4, 1fr);
            gap: 20px;
            margin: 20px 0;
        }}
        .stat-box {{
            padding: 20px;
            border-radius: 5px;
            text-align: center;
        }}
        .stat-box.valid {{ background-color: #d4edda; border-left: 5px solid #28a745; }}
        .stat-box.suspicious {{ background-color: #fff3cd; border-left: 5px solid #ffc107; }}
        .stat-box.invalid {{ background-color: #f8d7da; border-left: 5px solid #dc3545; }}
        .stat-box.skipped {{ background-color: #e2e3e5; border-left: 5px solid #6c757d; }}
        .stat-number {{
            font-size: 36px;
            font-weight: bold;
            margin: 10px 0;
        }}
        .stat-label {{
            font-size: 14px;
            color: #666;
            text-transform: uppercase;
        }}
        table {{
            width: 100%;
            border-collapse: collapse;
            margin: 20px 0;
        }}
        th, td {{
            padding: 12px;
            text-align: left;
            border-bottom: 1px solid #ddd;
        }}
        th {{
            background-color: #4CAF50;
            color: white;
        }}
        tr:hover {{ background-color: #f5f5f5; }}
        .status-badge {{
            padding: 4px 8px;
            border-radius: 3px;
            font-size: 12px;
            font-weight: bold;
        }}
        .status-badge.valid {{ background-color: #28a745; color: white; }}
        .status-badge.suspicious {{ background-color: #ffc107; color: black; }}
        .status-badge.invalid {{ background-color: #dc3545; color: white; }}
        .status-badge.skipped {{ background-color: #6c757d; color: white; }}
    </style>
</head>
<body>
    <div class="container">
        <h1>CellProfiler Feature Validation Report</h1>

        <div class="summary">
            <div class="stat-box valid">
                <div class="stat-label">Valid</div>
                <div class="stat-number">{status_counts.get('VALID', 0)}</div>
            </div>
            <div class="stat-box suspicious">
                <div class="stat-label">Suspicious</div>
                <div class="stat-number">{status_counts.get('SUSPICIOUS', 0)}</div>
            </div>
            <div class="stat-box invalid">
                <div class="stat-label">Invalid</div>
                <div class="stat-number">{status_counts.get('INVALID', 0)}</div>
            </div>
            <div class="stat-box skipped">
                <div class="stat-label">Skipped</div>
                <div class="stat-number">{status_counts.get('SKIPPED', 0)}</div>
            </div>
        </div>

        <h2>Validation Details by Compartment</h2>
        <table>
            <tr>
                <th>Compartment</th>
                <th>Valid</th>
                <th>Suspicious</th>
                <th>Invalid</th>
                <th>Total</th>
            </tr>
"""

    # Add compartment breakdown
    for compartment in compartment_counts.index:
        row = compartment_counts.loc[compartment]
        total = row.sum()
        html_content += f"""
            <tr>
                <td><strong>{compartment}</strong></td>
                <td>{row.get('VALID', 0)}</td>
                <td>{row.get('SUSPICIOUS', 0)}</td>
                <td>{row.get('INVALID', 0)}</td>
                <td><strong>{total}</strong></td>
            </tr>
"""

    # Add invalid features table
    invalid_df = df[df['validation_status'] == 'INVALID'].head(20)
    html_content += """
        </table>

        <h2>Invalid Features (Top 20)</h2>
        <table>
            <tr>
                <th>Feature Name</th>
                <th>Compartment</th>
                <th>Channel</th>
                <th>Reason</th>
            </tr>
"""

    for _, row in invalid_df.iterrows():
        html_content += f"""
            <tr>
                <td><code>{row['feature_name']}</code></td>
                <td>{row['compartment']}</td>
                <td>{row['channel']}</td>
                <td>{row['reason']}</td>
            </tr>
"""

    html_content += """
        </table>

        <p style="margin-top: 40px; color: #666; font-size: 12px;">
            Generated by CellProfiler Feature Validator
        </p>
    </div>
</body>
</html>
"""

    with open(output_path, 'w') as f:
        f.write(html_content)


if __name__ == '__main__':
    main()

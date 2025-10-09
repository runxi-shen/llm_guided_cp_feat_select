import marimo

__generated_with = "0.16.5"
app = marimo.App(width="full", auto_download=["ipynb"])


@app.cell
def _():
    import marimo as mo
    return (mo,)


@app.cell
def _(mo):
    mo.md(r"""# Iterative Feature Refinement with LLM-Guided Validation""")
    return


@app.cell
def _():
    import os
    import sys
    import json
    import pandas as pd
    import numpy as np
    import matplotlib.pyplot as plt
    import seaborn as sns
    import anthropic
    from pathlib import Path
    from dotenv import load_dotenv
    from sklearn.model_selection import train_test_split
    load_dotenv()

    # Change to notebook directory
    notebook_dir = os.path.dirname(os.path.abspath(__file__)) if '__file__' in globals() else os.getcwd()
    os.chdir(notebook_dir)

    # Add scripts directory to path
    sys.path.append("../scripts")
    sys.path.append("../scripts/llm_guided")

    from utils import find_feat_cols, find_meta_cols, experimental_runner, auroc_report
    from biological_rules import BiologicalValidator

    # Import refinement functions
    sys.path.insert(0, "../scripts")
    from importlib import import_module

    # Import the refinement module
    refinement_module = import_module("xrfm_iterative_feat_refinement")

    # Extract the functions we need
    iterative_feature_refinement = refinement_module.iterative_feature_refinement
    FeatureDecisionStatus = refinement_module.FeatureDecisionStatus
    return (
        BiologicalValidator,
        FeatureDecisionStatus,
        auroc_report,
        experimental_runner,
        find_meta_cols,
        iterative_feature_refinement,
        json,
        np,
        os,
        pd,
        plt,
        sns,
        train_test_split,
    )


@app.cell
def _(mo):
    mo.md(r"""## Configuration""")
    return


@app.cell
def _():
    # Configuration parameters
    CONFIG = {
        'data_path': '../data/interim/large_files/ccm2/ccm2_V53I_feat_nonnull.csv',
        'output_dir': '../data/processed/feature_refinement',
        'config_path': '../data/processed/llm_configs/compartment_rules.yaml',
        'max_rounds': 3,
        'reduction_rate': 0.8,
        'min_features': 50,
        'corr_threshold': 0.8,  # Lowered from 0.9 to find more alternatives
        'agop_threshold': 1e-4,
        'use_go': False,  # Set to True to enable GO validation (slower)
        'verbose': False
        # Note: We run both strict_mode=True and strict_mode=False explicitly below
    }
    return (CONFIG,)


@app.cell
def _(mo):
    mo.md(r"""## Load Data""")
    return


@app.cell
def _(CONFIG, pd):
    # Load data
    print(f"Loading data from {CONFIG['data_path']}...")
    df_full = pd.read_csv(CONFIG['data_path'])

    # Create labels
    labels = df_full["Metadata_gene_allele"].apply(lambda x: 0 if "_" in x else 1)
    df_full = df_full.copy()
    df_full["Label"] = labels

    print(f"Data loaded: {df_full.shape[0]} samples, {df_full.shape[1]} columns")
    print(f"Label distribution: {df_full['Label'].value_counts().to_dict()}")
    return (df_full,)


@app.cell
def _(mo):
    mo.md(r"""## Baseline Performance (All Features)""")
    return


@app.cell
def _(df_full, experimental_runner, mo, train_test_split):
    # Train/test split
    df_train, df_test = train_test_split(df_full, test_size=0.2, random_state=42)

    print(f"Train: {df_train.shape[0]} samples")
    print(f"Test: {df_test.shape[0]} samples")

    # Run experimental_runner on ALL features (baseline)
    print("Running baseline xRFM with ALL features...")

    xrfm_feat_baseline_df, xrfm_pred_baseline_df, xrfm_class_res_baseline_df = experimental_runner(
        df_full,
        feat_type="GFP",
        classifier_type='xrfm'
    )

    # Save baseline results
    xrfm_pred_baseline_df.to_parquet("../data/interim/large_files/ccm2/xrfm_predictions_baseline.parquet")
    xrfm_feat_baseline_df.to_csv("../data/interim/large_files/ccm2/xrfm_feat_importance_baseline.csv")

    xgb_feat_baseline_df, xgb_pred_baseline_df, xgb_class_res_baseline_df = experimental_runner(
        df_full,
        feat_type="GFP",
        classifier_type='xgb'
    )

    # Save baseline results
    xgb_pred_baseline_df.to_parquet("../data/interim/large_files/ccm2/xgb_predictions_baseline.parquet")
    xgb_feat_baseline_df.to_csv("../data/interim/large_files/ccm2/xgb_feat_importance_baseline.csv")

    print(f"\n✓ Baseline results saved")
    print(f"  Features: {len([c for c in xrfm_feat_baseline_df.columns if not c.startswith('Metadata_')])}")

    mo.output.clear()
    return df_test, df_train, xrfm_feat_baseline_df


@app.cell
def _(mo):
    mo.md(r"""## Initialize Refinement Components""")
    return


@app.cell
def _(BiologicalValidator, CONFIG, os):
    # Initialize LLM client
    api_key = os.getenv("ANTHROPIC_API_KEY")
    if not api_key:
        raise ValueError("ANTHROPIC_API_KEY not set")

    import anthropic as anthropic_lib
    llm_client = anthropic_lib.Anthropic(api_key=api_key)

    # Initialize biological validator
    validator = BiologicalValidator(CONFIG['config_path'], use_go=CONFIG['use_go'])

    print("✓ LLM client initialized")
    print(f"✓ Biological validator initialized (GO validation: {CONFIG['use_go']})")
    return llm_client, validator


@app.cell
def _(mo):
    mo.md(r"""## Run Iterative Feature Refinement (STRICT MODE)""")
    return


@app.cell
def _(
    CONFIG,
    df_test,
    df_train,
    iterative_feature_refinement,
    llm_client,
    mo,
    validator,
):
    # Run iterative refinement in STRICT mode
    print("Starting iterative feature refinement (STRICT MODE - removes all invalid features)...")

    refined_features_strict, history_df_strict, all_decisions_strict = iterative_feature_refinement(
        df_train=df_train,
        df_test=df_test,
        llm_client=llm_client,
        validator=validator,
        max_rounds=CONFIG['max_rounds'],
        reduction_rate=CONFIG['reduction_rate'],
        min_features=CONFIG['min_features'],
        corr_threshold=CONFIG['corr_threshold'],
        agop_threshold=CONFIG['agop_threshold'],
        verbose=CONFIG['verbose'],
        strict_mode=True  # STRICT: remove all invalid features
    )

    print(f"\n✓ Strict refinement complete!")
    print(f"  Final features: {len(refined_features_strict)}")

    mo.output.clear()
    return all_decisions_strict, history_df_strict, refined_features_strict


@app.cell
def _(mo):
    mo.md(r"""## Run Iterative Feature Refinement (PERMISSIVE MODE)""")
    return


@app.cell
def _(
    CONFIG,
    df_test,
    df_train,
    iterative_feature_refinement,
    llm_client,
    mo,
    validator,
):
    # Run iterative refinement in PERMISSIVE mode
    print("Starting iterative feature refinement (PERMISSIVE MODE - keeps invalid with warnings)...")

    refined_features_permissive, history_df_permissive, all_decisions_permissive = iterative_feature_refinement(
        df_train=df_train,
        df_test=df_test,
        llm_client=llm_client,
        validator=validator,
        max_rounds=CONFIG['max_rounds'],
        reduction_rate=CONFIG['reduction_rate'],
        min_features=CONFIG['min_features'],
        corr_threshold=CONFIG['corr_threshold'],
        agop_threshold=CONFIG['agop_threshold'],
        verbose=CONFIG['verbose'],
        strict_mode=False  # PERMISSIVE: keep invalid features with warnings
    )

    print(f"\n✓ Permissive refinement complete!")
    print(f"  Final features: {len(refined_features_permissive)}")

    mo.output.clear()
    return (
        all_decisions_permissive,
        history_df_permissive,
        refined_features_permissive,
    )


@app.cell
def _(mo):
    mo.md(r"""## Strict Mode Summary""")
    return


@app.cell
def _(
    FeatureDecisionStatus,
    all_decisions_strict,
    history_df_strict,
    refined_features_strict,
):
    # Display strict mode refinement summary
    print("="*80)
    print("STRICT MODE REFINEMENT SUMMARY")
    print("="*80)
    print(f"\nFinal feature count: {len(refined_features_strict)}")

    print("\nRefinement History:")
    print(history_df_strict)

    # Status distribution
    print("\nFinal Feature Status Distribution:")
    status_counts_strict = {}
    for dec in all_decisions_strict:
        if dec.replacement and dec.replacement in refined_features_strict:
            status_counts_strict[dec.status.value] = status_counts_strict.get(dec.status.value, 0) + 1
        elif dec.feature in refined_features_strict:
            status_counts_strict[dec.status.value] = status_counts_strict.get(dec.status.value, 0) + 1

    for status, count in sorted(status_counts_strict.items()):
        print(f"  {status}: {count}")

    # Show removed features
    removed = [d for d in all_decisions_strict if d.status == FeatureDecisionStatus.REMOVED]
    if removed:
        print(f"\n🗑️  REMOVED ({len(removed)} features):")
        for r in removed[:5]:  # Show first 5
            print(f"  - {r.feature[:60]}...")
            print(f"    Reason: {r.validation_reason[:80]}...")
        if len(removed) > 5:
            print(f"  ... and {len(removed) - 5} more")
    else:
        print("\n✓ No features removed")

    history_df_strict
    return


@app.cell
def _(mo):
    mo.md(r"""## Permissive Mode Summary""")
    return


@app.cell
def _(
    FeatureDecisionStatus,
    all_decisions_permissive,
    history_df_permissive,
    refined_features_permissive,
):
    # Display permissive mode refinement summary
    print("="*80)
    print("PERMISSIVE MODE REFINEMENT SUMMARY")
    print("="*80)
    print(f"\nFinal feature count: {len(refined_features_permissive)}")

    print("\nRefinement History:")
    print(history_df_permissive)

    # Status distribution
    print("\nFinal Feature Status Distribution:")
    status_counts_permissive = {}
    for dec_strict in all_decisions_permissive:
        if dec_strict.replacement and dec_strict.replacement in refined_features_permissive:
            status_counts_permissive[dec_strict.status.value] = status_counts_permissive.get(dec_strict.status.value, 0) + 1
        elif dec_strict.feature in refined_features_permissive:
            status_counts_permissive[dec_strict.status.value] = status_counts_permissive.get(dec_strict.status.value, 0) + 1

    for status_, count_ in sorted(status_counts_permissive.items()):
        print(f"  {status_}: {count_}")

    # Show warnings
    warnings = [d for d in all_decisions_permissive
                if d.status == FeatureDecisionStatus.INVALID_WARNING
                and (d.feature in refined_features_permissive or (d.replacement and d.replacement in refined_features_permissive))]

    if warnings:
        print(f"\n⚠ WARNINGS ({len(warnings)} features):")
        for w in warnings[:5]:  # Show first 5
            print(f"  - {w.feature[:60]}...")
            print(f"    Reason: {w.validation_reason[:80]}...")
        if len(warnings) > 5:
            print(f"  ... and {len(warnings) - 5} more")
    else:
        print("\n✓ No warnings issued")

    history_df_permissive
    return


@app.cell
def _(mo):
    mo.md(r"""## Evaluate Strict Mode Features""")
    return


@app.cell
def _(
    df_full,
    experimental_runner,
    find_meta_cols,
    mo,
    refined_features_strict,
):
    # Prepare data with strict mode features only
    meta_cols = find_meta_cols(df_full)
    df_refined_strict = df_full[meta_cols + refined_features_strict].copy()

    print(f"Evaluating STRICT mode feature set ({len(refined_features_strict)} features)...")

    # Run experimental_runner on STRICT features
    xrfm_feat_strict_df, xrfm_pred_strict_df, xrfm_class_res_strict_df = experimental_runner(
        df_refined_strict,
        feat_type="GFP",
        classifier_type='xrfm',
    )

    # Save strict mode results
    xrfm_pred_strict_df.to_parquet("../data/interim/large_files/ccm2/xrfm_predictions_strict.parquet")
    xrfm_feat_strict_df.to_csv("../data/interim/large_files/ccm2/xrfm_feat_importance_strict.csv")

    # Run experimental_runner on STRICT features
    xgb_feat_strict_df, xgb_pred_strict_df, xgb_class_res_strict_df = experimental_runner(
        df_refined_strict,
        feat_type="GFP",
        classifier_type='xgb',
    )

    # Save strict mode results
    xgb_pred_strict_df.to_parquet("../data/interim/large_files/ccm2/xgb_predictions_strict.parquet")
    xgb_feat_strict_df.to_csv("../data/interim/large_files/ccm2/xgb_feat_importance_strict.csv")

    print(f"\n✓ Strict mode results saved")

    mo.output.clear()
    return (xrfm_feat_strict_df,)


@app.cell
def _(mo):
    mo.md(r"""## Evaluate Permissive Mode Features""")
    return


@app.cell
def _(
    df_full,
    experimental_runner,
    find_meta_cols,
    mo,
    refined_features_permissive,
):
    # Prepare data with permissive mode features only
    meta_cols_permissive = find_meta_cols(df_full)
    df_refined_permissive = df_full[meta_cols_permissive + refined_features_permissive].copy()

    print(f"Evaluating PERMISSIVE mode feature set ({len(refined_features_permissive)} features)...")

    # Run experimental_runner on PERMISSIVE features
    xrfm_feat_permissive_df, xrfm_pred_permissive_df, xrfm_class_res_permissive_df = experimental_runner(
        df_refined_permissive,
        feat_type="GFP",
        classifier_type='xrfm',
    )

    # Save permissive mode results
    xrfm_pred_permissive_df.to_parquet("../data/interim/large_files/ccm2/xrfm_predictions_permissive.parquet")
    xrfm_feat_permissive_df.to_csv("../data/interim/large_files/ccm2/xrfm_feat_importance_permissive.csv")

    # Run experimental_runner on PERMISSIVE features
    xgb_feat_permissive_df, xgb_pred_permissive_df, xgb_class_res_permissive_df = experimental_runner(
        df_refined_permissive,
        feat_type="GFP",
        classifier_type='xgb',
    )

    # Save permissive mode results
    xgb_pred_permissive_df.to_parquet("../data/interim/large_files/ccm2/xgb_predictions_permissive.parquet")
    xgb_feat_permissive_df.to_csv("../data/interim/large_files/ccm2/xgb_feat_importance_permissive.csv")

    print(f"\n✓ Permissive mode results saved")

    mo.output.clear()
    return (xrfm_feat_permissive_df,)


@app.cell
def _(mo):
    mo.md(r"""## Performance Comparison""")
    return


@app.cell
def _(auroc_report):
    # THREE-WAY COMPARISON: Baseline vs Permissive vs Strict
    print("="*80)
    print("THREE-WAY PERFORMANCE COMPARISON")
    print("="*80)

    print("\n" + "="*80)
    print("IMPROVEMENTS vs BASELINE")
    print("="*80)

    auroc_report("../data/interim/large_files/ccm2/xrfm_predictions_baseline.parquet")
    auroc_report("../data/interim/large_files/ccm2/xgb_predictions_baseline.parquet")

    print("\nPermissive Mode:")
    auroc_report("../data/interim/large_files/ccm2/xrfm_predictions_permissive.parquet")
    auroc_report("../data/interim/large_files/ccm2/xgb_predictions_permissive.parquet")

    print("\nStrict Mode:")
    auroc_report("../data/interim/large_files/ccm2/xrfm_predictions_strict.parquet")
    auroc_report("../data/interim/large_files/ccm2/xgb_predictions_strict.parquet")
    return


@app.cell
def _(
    np,
    pd,
    plt,
    sns,
    xrfm_feat_baseline_df,
    xrfm_feat_permissive_df,
    xrfm_feat_strict_df,
):
    # # Need to load the feature importance dataframes
    # xrfm_feat_baseline_df = pd.read_csv("../data/interim/large_files/ccm2/xrfm_feat_importance_baseline.csv")
    # xrfm_feat_strict_df = pd.read_csv("../data/interim/large_files/ccm2/xrfm_feat_importance_strict.csv")
    # xrfm_feat_permissive_df = pd.read_csv("../data/interim/large_files/ccm2/xrfm_feat_importance_permissive.csv")

    top_num = 10

    # Get feature columns (excluding metadata)
    baseline_feat_cols = [c for c in xrfm_feat_baseline_df.columns if not c.startswith('Metadata_') and c not in ['Group1', 'Group2']]
    strict_feat_cols = [c for c in xrfm_feat_strict_df.columns if not c.startswith('Metadata_') and c not in ['Group1', 'Group2']]
    permissive_feat_cols = [c for c in xrfm_feat_permissive_df.columns if not c.startswith('Metadata_') and c not in ['Group1', 'Group2']]

    # Calculate mean importance for each mode
    baseline_mean_importance = xrfm_feat_baseline_df[baseline_feat_cols].mean().sort_values(ascending=False)
    strict_mean_importance = xrfm_feat_strict_df[strict_feat_cols].mean().sort_values(ascending=False)
    permissive_mean_importance = xrfm_feat_permissive_df[permissive_feat_cols].mean().sort_values(ascending=False)

    # Get top 15 from each mode
    baseline_top15 = set(baseline_mean_importance.head(top_num).index.tolist())
    strict_top15 = set(strict_mean_importance.head(top_num).index.tolist())
    permissive_top15 = set(permissive_mean_importance.head(top_num).index.tolist())

    # Combine unique features
    all_top_features = list(baseline_top15 | strict_top15 | permissive_top15)

    # Create comparison dataframe
    feat_comparison_df = pd.DataFrame({
      'Baseline': [baseline_mean_importance.get(f, 0) for f in all_top_features],
      'Strict': [strict_mean_importance.get(f, 0) for f in all_top_features],
      'Permissive': [permissive_mean_importance.get(f, 0) for f in all_top_features]
    }, index=all_top_features)

    # Sort by sum of importances
    feat_comparison_df['sum'] = feat_comparison_df.sum(axis=1)
    feat_comparison_df = feat_comparison_df.sort_values('sum', ascending=False).drop('sum', axis=1)

    # Take top 25 for visualization
    feat_comparison_df = feat_comparison_df.head(25)

    # Create heatmap
    fig, ax = plt.subplots(figsize=(17, 5))

    # Replace 0 with NaN for better visualization
    heatmap_data = feat_comparison_df.copy()
    heatmap_data = heatmap_data.replace(0, np.nan)

    sns.heatmap(
      heatmap_data.T,
      annot=True,
      fmt='.3f',
      cmap='YlOrRd',
      cbar_kws={'label': 'Mean Feature Importance'},
      ax=ax,
      linewidths=0.5,
      linecolor='white',
      mask=heatmap_data.T.isna(),
      vmin=0,
      vmax=feat_comparison_df.max().max()
    )

    # Add N/A for missing features
    for i, mode in enumerate(['Baseline', 'Strict', 'Permissive']):
      for j, feature in enumerate(feat_comparison_df.index):
          if pd.isna(heatmap_data.loc[feature, mode]):
              ax.text(j + 0.5, i + 0.5, 'N/A', ha='center', va='center',
                     fontsize=9, fontweight='bold', color='gray')

    ax.set_title(f'Feature Importance: Baseline vs Strict vs Permissive (Top {top_num})',
              fontsize=16, fontweight='bold', pad=20)
    ax.set_xlabel('Features', fontsize=13)
    ax.set_ylabel('Mode', fontsize=13)

    # Truncate long feature names for readability
    xlabels = [label.get_text()[:60] + '...' if len(label.get_text()) > 60 else label.get_text()
             for label in ax.get_xticklabels()]
    ax.set_xticklabels(xlabels, rotation=45, ha='right', fontsize=10)
    ax.set_yticklabels(['Baseline (All)', 'Strict (No Invalid)', 'Permissive (Warnings)'],
                    rotation=0, fontsize=11)

    plt.tight_layout()

    print(f"Total unique features in top 15 from each mode: {len(all_top_features)}")
    print(f"Displaying top 25 by total importance")

    plt.show()
    return


@app.cell
def _(mo):
    mo.md(r"""## Save Final Results""")
    return


@app.cell
def _(
    CONFIG,
    all_decisions_permissive,
    all_decisions_strict,
    history_df_permissive,
    history_df_strict,
    json,
    os,
    pd,
    refined_features_permissive,
    refined_features_strict,
):
    # Save refinement results for BOTH modes
    os.makedirs(CONFIG['output_dir'], exist_ok=True)

    # Save STRICT mode results
    with open(f"{CONFIG['output_dir']}/refined_features_strict.json", 'w') as f:
        json.dump({
            'features': refined_features_strict,
            'count': len(refined_features_strict),
            'mode': 'strict'
        }, f, indent=2)

    history_df_strict.to_csv(f"{CONFIG['output_dir']}/refinement_history_strict.csv", index=False)

    decisions_df_strict = pd.DataFrame([d.to_dict() for d in all_decisions_strict])
    decisions_df_strict.to_csv(f"{CONFIG['output_dir']}/feature_decisions_strict.csv", index=False)

    # Save PERMISSIVE mode results
    with open(f"{CONFIG['output_dir']}/refined_features_permissive.json", 'w') as f:
        json.dump({
            'features': refined_features_permissive,
            'count': len(refined_features_permissive),
            'mode': 'permissive'
        }, f, indent=2)

    history_df_permissive.to_csv(f"{CONFIG['output_dir']}/refinement_history_permissive.csv", index=False)

    decisions_df_permissive = pd.DataFrame([d.to_dict() for d in all_decisions_permissive])
    decisions_df_permissive.to_csv(f"{CONFIG['output_dir']}/feature_decisions_permissive.csv", index=False)

    print("✓ Results saved to:", CONFIG['output_dir'])
    print(f"  - Strict mode: {len(refined_features_strict)} features")
    print(f"  - Permissive mode: {len(refined_features_permissive)} features")
    return


@app.cell
def _(mo):
    mo.md(
        r"""
    ## Summary

    This notebook performs iterative feature refinement using:
    1. **xRFM training** for AGOP importance scores
    2. **Biological validation** to check feature validity
    3. **LLM-guided ranking** for interpretability
    4. **Performance-aware replacement** to maintain model quality

    The refined feature set is then evaluated using the same `experimental_runner`
    function used in the original analysis, allowing direct performance comparison.

    ### Key Metrics
    - **Baseline**: Uses all features
    - **Refined**: Uses LLM-guided, biologically validated features
    - Compare AUROC, AUPRC, and feature count
    """
    )
    return


if __name__ == "__main__":
    app.run()

import marimo

__generated_with = "0.16.5"
app = marimo.App(width="full", auto_download=["ipynb"])


@app.cell
def _():
    import marimo as mo
    return (mo,)


@app.cell
def _(mo):
    mo.md(r"""# Compare XGBoost vs xRFM Classifier Performances""")
    return


@app.cell
def _():
    import os
    import sys
    import polars as pl
    import pyarrow as pa
    import pyarrow.parquet as pq
    import torch
    import pandas as pd
    import numpy as np
    import seaborn as sns
    import matplotlib.pyplot as plt
    from xrfm import xRFM
    from sklearn.model_selection import train_test_split
    from sklearn.metrics import roc_auc_score
    from pycytominer.operations import correlation_threshold, variance_threshold
    from pycytominer.feature_select import feature_select

    # Change to notebook directory
    notebook_dir = os.path.dirname(os.path.abspath(__file__)) if '__file__' in globals() else os.getcwd()
    os.chdir(notebook_dir)

    # Add parent directory to path
    sys.path.append("../scripts/")
    from utils import experimental_runner, find_feat_cols, select_features, auroc_report, calculate_auroc_per_classifier
    sys.path.append("../scripts/llm_guided")
    from biological_rules import BiologicalValidator, validate_feature_set, ValidationStatus
    return (
        BiologicalValidator,
        auroc_report,
        experimental_runner,
        find_feat_cols,
        np,
        pd,
        plt,
        sns,
        validate_feature_set,
    )


@app.cell
def _(mo):
    mo.md(r"""## Loading data""")
    return


@app.cell
def _(pd):
    # normalized_ccm2_profiles_filtered_gfp = pl.read_parquet("../data/raw/large_files/ccm2/gfp_filtered_var_mad_sc_cp_profiles.parquet") ## 6.9G, be careful! You can't write to git repo directly and sync, make sure it is ignored!

    # normalized_ccm2_profiles_filtered_gfp_v53i = normalized_ccm2_profiles_filtered_gfp.filter(
    #     (pl.col("Metadata_refvar_gfp_adj_classify").str.contains("CCM2_Val53Ile"))
    # )
    # normalized_ccm2_profiles_filtered_gfp_v53i_feat = normalized_ccm2_profiles_filtered_gfp_v53i.select(
    #     [c for c in normalized_ccm2_profiles_filtered_gfp_v53i.columns if "Metadata_" in c or "GFP" in c]
    # )
    # normalized_ccm2_profiles_filtered_gfp_v53i_feat.write_csv(
    #     "../data/interim/large_files/ccm2/ccm2_V53I.csv"
    # )

    # normalized_ccm2_profiles_filtered_gfp_v53i_feat = pl.read_csv("../data/interim/large_files/ccm2/ccm2_V53I.csv")
    # normalized_ccm2_profiles_filtered_gfp_v53i_feat_pd = normalized_ccm2_profiles_filtered_gfp_v53i_feat.to_pandas()
    # features = find_feat_cols(normalized_ccm2_profiles_filtered_gfp_v53i_feat_pd)
    # low_variance = variance_threshold(normalized_ccm2_profiles_filtered_gfp_v53i_feat_pd, features)
    # features = [f for f in features if f not in low_variance]
    # high_corr = correlation_threshold(normalized_ccm2_profiles_filtered_gfp_v53i_feat_pd, features)

    # # perform pycytominer feature selection
    # normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel = select_features(normalized_ccm2_profiles_filtered_gfp_v53i_feat.to_pandas()).copy()

    # ## only remove null features
    # normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull = feature_select(normalized_ccm2_profiles_filtered_gfp_v53i_feat.to_pandas(), operation='blocklist', image_features=False).copy()
    # normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull = feature_select(normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull, operation='drop_na_columns', image_features=False)

    # normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel.to_csv("../data/interim/large_files/ccm2/ccm2_V53I_feat_sel_pyct_default.csv", index=False)
    # normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull.to_csv("../data/interim/large_files/ccm2/ccm2_V53I_feat_nonnull.csv", index=False)

    normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel = pd.read_csv("../data/interim/large_files/ccm2/ccm2_V53I_feat_sel_pyct_default.csv")
    normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull = pd.read_csv("../data/interim/large_files/ccm2/ccm2_V53I_feat_nonnull.csv")
    return (
        normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull,
        normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel,
    )


@app.cell
def _(
    experimental_runner,
    mo,
    normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel,
):
    xgb_feat_df, xgb_pred_df, xgb_class_res_df = experimental_runner(
        normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel,
        feat_type="GFP"
    )
    xgb_pred_df.to_parquet("../data/interim/large_files/ccm2/v53i_xgb_predictions.parquet")
    xgb_feat_df.to_csv("../data/interim/large_files/ccm2/v53i_xgb_feat_importance.csv")

    mo.output.clear()
    return


@app.cell
def _(
    experimental_runner,
    mo,
    normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel,
):
    # Create a log file
    xrfm_feat_df, xrfm_pred_df, xrfm_class_res_df = experimental_runner(
        normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel,
        feat_type="GFP",
        classifier_type='xrfm',
    )
    xrfm_pred_df.to_parquet("../data/interim/large_files/ccm2/v53i_xrfm_predictions.parquet")
    xrfm_feat_df.to_csv("../data/interim/large_files/ccm2/v53i_xrfm_feat_importance.csv")

    mo.output.clear()
    return


@app.cell
def _(mo):
    mo.md(r"""## Prediction Performance Analysis""")
    return


@app.cell
def _(auroc_report):
    auroc_report("../data/interim/large_files/ccm2/v53i_xgb_predictions.parquet")
    auroc_report("../data/interim/large_files/ccm2/v53i_xrfm_predictions.parquet")
    return


@app.cell
def _(mo):
    mo.md(r"""## Feature Importance Analysis: XGBoost vs xRFM""")
    return


@app.cell
def _(np, pd, plt, sns):
    def feature_importance_analysis(feat_importance_dict, top_feat_num=10):
        # Load feature importance files
        # xgb_feat_importance = pd.read_csv("../data/interim/large_files/ccm2/xgb_feat_importance.csv", index_col=0)
        # xrfm_feat_importance = pd.read_csv("../data/interim/large_files/ccm2/xrfm_feat_importance.csv", index_col=0)

        mean_importance_dict = {
            clf: feat_importance[
                [c for c in feat_importance.columns if not c.startswith('Metadata_') and c not in ['Group1', 'Group2']]
            ].mean().sort_values(ascending=False)
            for clf, feat_importance in feat_importance_dict.items()
        }

        all_top_features = list(set().union(*[
            mean_importance.head(top_feat_num).index.tolist()
            for mean_importance in mean_importance_dict.values()
        ]))
        # # Get feature columns (exclude metadata)
        # xgb_feat_cols = [c for c in xgb_feat_importance.columns if not c.startswith('Metadata_') and c not in ['Group1', 'Group2']]
        # xrfm_feat_cols = [c for c in xrfm_feat_importance.columns if not c.startswith('Metadata_') and c not in ['Group1', 'Group2']]

        # # Calculate mean importance across all classifiers
        # xgb_mean_importance = xgb_feat_importance[xgb_feat_cols].mean().sort_values(ascending=False)
        # xrfm_mean_importance = xrfm_feat_importance[xrfm_feat_cols].mean().sort_values(ascending=False)

        # # Get top 20 features from each
        # xgb_top20 = xgb_mean_importance.head(top_feat_num)
        # xrfm_top20 = xrfm_mean_importance.head(top_feat_num)

        # # Combine unique features from both
        # all_top_features = list(set(xgb_top20.index.tolist() + xrfm_top20.index.tolist()))

        # Create comparison dataframe
        comparison_df = pd.DataFrame({
            # 'XGBoost': [xgb_mean_importance.get(f, 0) for f in all_top_features],
            # 'xRFM': [xrfm_mean_importance.get(f, 0) for f in all_top_features]
            clf : [mean_importance.get(f, 0) for f in all_top_features]
            for clf, mean_importance in mean_importance_dict.items()
        }, index=all_top_features)

        # Sort by sum of importances
        comparison_df['sum'] = comparison_df['XGBoost'] + comparison_df['xRFM']
        comparison_df = comparison_df.sort_values('sum', ascending=False).drop('sum', axis=1)

        # Take top 30 for visualization
        comparison_df_top = comparison_df #.head(30)

        # Create heatmap
        fig, ax = plt.subplots(figsize=(9, 3))

        # Replace 0 with NaN for grey color
        heatmap_data = comparison_df_top.copy()
        heatmap_data = heatmap_data.replace(0, np.nan)

        # Create heatmap with annotations
        sns.heatmap(
            heatmap_data.T,
            annot=True,
            fmt='.3f',
            cmap='YlOrRd',
            cbar_kws={'label': 'Mean Feature Importance'},
            ax=ax,
            linewidths=0.2,
            linecolor='white',
            mask=heatmap_data.T.isna(),  # Mask NaN values to show as grey
            vmin=0,
            vmax=comparison_df_top.max().max()
        )

        ## Add grey cells for missing features
        for i, classifier in enumerate(['XGBoost', 'xRFM']):
            for j, feature in enumerate(comparison_df_top.index):
                if pd.isna(heatmap_data.loc[feature, classifier]):
                    # ax.add_patch(plt.Rectangle((j, i), 1, 1, fill=True, color='lightgrey', zorder=2))
                    ax.text(j + 0.5, i + 0.5, 'N/A', ha='center', va='center', fontsize=10)

        ax.set_title(f'Feature Importance Comparison: XGBoost vs xRFM (Top {top_feat_num} Features from Each)', fontsize=14, fontweight='bold')
        ax.set_xlabel('Features', fontsize=12)
        ax.set_ylabel('Classifier', fontsize=12)
        plt.xticks(rotation=45, ha='right')
        plt.yticks(rotation=0, ha='right')
        # plt.tight_layout()

        plt.show()
        # Display the plot
        # plt.gcf()
    return (feature_importance_analysis,)


@app.cell
def _(feature_importance_analysis, pd):
    feature_importance_analysis(
        feat_importance_dict={
            'XGBoost': pd.read_csv("../data/interim/large_files/ccm2/v53i_xgb_feat_importance.csv", index_col=0),
            'xRFM': pd.read_csv("../data/interim/large_files/ccm2/v53i_xrfm_feat_importance.csv", index_col=0)
        }
    )
    return


@app.cell
def _(
    find_feat_cols,
    normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull,
    plt,
    sns,
):
    features = find_feat_cols(normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull)
    normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull_pd = normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull
    normalized_ccm2_profiles_filtered_gfp_v53i_feat_pd_corr = normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull[features].corr(method="pearson").copy()
    # normalized_ccm2_profiles_filtered_gfp_v53i_feat_pd_corr["Cytoplasm_Correlation_RWC_DNA_GFP"].sort_values()

    g = sns.clustermap(
        normalized_ccm2_profiles_filtered_gfp_v53i_feat_pd_corr, 
        cmap="vlag", figsize=(10,10), vmin=-1, vmax=1, 
        cbar_pos=(-.05, .5, .02, .2)
    )
    g.ax_heatmap.tick_params(axis='both', labelsize=8)
    plt.show()
    return


@app.cell
def _(mo):
    mo.md(r"""## Biological validated feature selection""")
    return


@app.cell
def _(
    BiologicalValidator,
    normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel,
    validate_feature_set,
):
    validator = BiologicalValidator("../data/processed/llm_configs/compartment_rules.yaml", use_go=True)
    # Validate features
    print("Validating features...")
    results_df = validate_feature_set(
        [feat for feat in normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel.columns if "Metadata_" not in feat], 
        validator, show_progress=True
    )
    return (results_df,)


@app.cell
def _(
    experimental_runner,
    normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel,
    results_df,
):
    invalid_feats = results_df[results_df["validation_status"]=="INVALID"]["feature_name"].to_list()
    normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel_clean = normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel.drop(invalid_feats, axis=1)

    ## clean features
    xgb_feat_clean_df, xgb_pred_clean_df, xgb_class_res_clean_df = experimental_runner(
        normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel_clean,
        feat_type="GFP"
    )
    xgb_pred_clean_df.to_parquet("../data/interim/large_files/ccm2/v53i_xgb_predictions_clean.parquet")
    xgb_feat_clean_df.to_csv("../data/interim/large_files/ccm2/v53i_xgb_feat_importance_clean.csv")

    xrfm_feat_clean_df, xrfm_pred_clean_df, xrfm_class_res_clean_df = experimental_runner(
        normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel_clean,
        feat_type="GFP",
        classifier_type='xrfm',
    )
    xrfm_pred_clean_df.to_parquet("../data/interim/large_files/ccm2/v53i_xrfm_predictions_clean.parquet")
    xrfm_feat_clean_df.to_csv("../data/interim/large_files/ccm2/v53i_xrfm_feat_importance_clean.csv")
    return


@app.cell
def _(auroc_report):
    auroc_report("../data/interim/large_files/ccm2/v53i_xgb_predictions_clean.parquet")
    auroc_report("../data/interim/large_files/ccm2/v53i_xrfm_predictions_clean.parquet")
    return


@app.cell
def _(feature_importance_analysis, pd):
    feature_importance_analysis(
        feat_importance_dict={
            'XGBoost': pd.read_csv("../data/interim/large_files/ccm2/v53i_xgb_feat_importance_clean.csv", index_col=0),
            'xRFM': pd.read_csv("../data/interim/large_files/ccm2/v53i_xrfm_feat_importance_clean.csv", index_col=0)
        }
    )
    return


@app.cell
def _(mo):
    mo.md(
        f"""
    ## Results Summary

    ### Key Observations
    - xRFM performs feature learning internally without manual correlation-based filtering
    - XGBoost uses pre-selected features via correlation and variance thresholds
    - Feature importance patterns differ between the two approaches
    """
    )
    return


if __name__ == "__main__":
    app.run()

import marimo

__generated_with = "0.16.5"
app = marimo.App(width="medium")


@app.cell
def _(mo):
    mo.md(r"""# Investigating xRFM feature learning""")
    return


@app.cell
def _():
    import marimo as mo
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
    from utils import experimental_runner, find_feat_cols, select_features, auroc_report, calculate_auroc_per_classifier

    # Change to notebook directory
    notebook_dir = os.path.dirname(os.path.abspath(__file__)) if '__file__' in globals() else os.getcwd()
    os.chdir(notebook_dir)
    return auroc_report, experimental_runner, mo, np, pd


@app.cell
def _():
    xrfm_test_pq = "../data/interim/large_files/ccm2/xrfm_predictions_test_no_feat_sel.parquet"
    xrfm_test_feat_sel_pq = "../data/interim/large_files/ccm2/xrfm_predictions_test_feat_sel.parquet"
    return xrfm_test_feat_sel_pq, xrfm_test_pq


@app.cell
def _(pd):
    normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel = pd.read_csv("../data/interim/large_files/ccm2/ccm2_V53I_feat_sel_pyct_default.csv")
    normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull = pd.read_csv("../data/interim/large_files/ccm2/ccm2_V53I_feat_nonnull.csv")
    return (
        normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull,
        normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel,
    )


@app.cell
def _(normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull):
    normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull
    return


@app.cell
def _(
    experimental_runner,
    mo,
    normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull,
    normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel,
    xrfm_test_feat_sel_pq,
    xrfm_test_pq,
):
    # Create a log file
    xrfm_feat_df, xrfm_pred_df, xrfm_class_res_df = experimental_runner(
        normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull,
        feat_type="GFP",
        classifier_type='xrfm'
    )
    xrfm_pred_df.to_parquet(xrfm_test_pq)

    # Create a log file
    xrfm_feat_df, xrfm_pred_df, xrfm_class_res_df = experimental_runner(
        normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel,
        feat_type="GFP",
        classifier_type='xrfm'
    )
    xrfm_pred_df.to_parquet(xrfm_test_feat_sel_pq)

    mo.output.clear()
    return xrfm_class_res_df, xrfm_feat_df


@app.cell
def _(np, xrfm_feat_df):
    np.isclose(xrfm_feat_df[[c for c in xrfm_feat_df.columns if "Metadata_" not in c and "Group" not in c]].sum().values, 0).sum()
    return


@app.cell
def _(auroc_report, xrfm_test_feat_sel_pq, xrfm_test_pq):
    auroc_report(xrfm_test_pq)
    auroc_report(xrfm_test_feat_sel_pq)
    return


@app.cell
def _(xrfm_class_res_df):
    xrfm_class_res_df
    return


if __name__ == "__main__":
    app.run()

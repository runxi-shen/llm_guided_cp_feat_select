import marimo

__generated_with = "0.16.5"
app = marimo.App(width="full")


@app.cell
def _():
    import marimo as mo
    return


@app.cell
def _():
    import os
    import polars as pl
    import pyarrow as pa
    import pyarrow.parquet as pq
    import torch
    from xrfm import xRFM
    from sklearn.model_selection import train_test_split
    from utils import experimental_runner, select_features
    return experimental_runner, os, pa, pl, pq, select_features


@app.cell
def _(pl, select_features):
    normalized_ccm2_profiles_filtered_gfp = pl.read_parquet(f"../data/raw/large_files/gfp_filtered_var_mad_sc_cp_profiles.parquet") ## 6.9G, be careful! You can't write to git repo directly and sync, make sure it is ignored!

    normalized_ccm2_profiles_filtered_gfp_v53i = normalized_ccm2_profiles_filtered_gfp.filter(
        (pl.col("Metadata_refvar_gfp_adj_classify").str.contains("CCM2_Val53Ile"))
    )

    normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel = normalized_ccm2_profiles_filtered_gfp_v53i.select(
        [c for c in normalized_ccm2_profiles_filtered_gfp_v53i.columns if "Metadata_" in c or "GFP" in c]
    ).to_pandas()

    normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel = select_features(normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel)
    normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel.shape
    return (normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel,)


@app.cell
def _():
    # normalized_ccm2_profiles_filtered_gfp_v53i.select(
    #     ["Metadata_CellID","Metadata_gene_allele"] + [c for c in normalized_ccm2_profiles_filtered_gfp_v53i.columns if "GFP" in c]
    # ).write_csv(
    #     "../data/interim/ccm2_V53I.csv"
    # )
    return


@app.cell
def _(
    experimental_runner,
    normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel,
    os,
    pa,
    pq,
):
    # Create a log file
    logfile_path = os.path.join("../data/interim/large_files/classify.log")

    # Output the prediction.parquet schema
    schema = pa.schema([
        ("Classifier_ID", pa.string()),
        ("CellID", pa.string()),
        ("Label", pa.int64()),
        ("Prediction", pa.float32()),
        ("Metadata_Feature_Type", pa.string()),
        ("Metadata_Control", pa.bool_()),
    ])
    writer = pq.ParquetWriter("../data/interim/large_files/predictions.parquet", schema, compression="gzip")

    with open(logfile_path, "w") as log_file:
        experimental_runner(
            normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel,
            pq_writer=writer,
            log_file=log_file,
            feat_type="GFP"
        )
    return


@app.cell
def _():
    return


if __name__ == "__main__":
    app.run()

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
    from tqdm import tqdm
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
        calculate_auroc_per_classifier,
        experimental_runner,
        np,
        pd,
        pl,
        plt,
        select_features,
        sns,
        tqdm,
        validate_feature_set,
    )


@app.cell
def _(mo):
    mo.md(r"""## Loading data""")
    return


@app.cell
def _(
    BiologicalValidator,
    experimental_runner,
    pd,
    pl,
    select_features,
    tqdm,
    validate_feature_set,
):
    def run_classification(gene, classifier_type, valid=""):
        normalized_gene_profiles_filtered_gfp = pl.read_parquet(f"../data/raw/large_files/{gene}/gfp_filtered_var_mad_sc_cp_profiles.parquet") 
        normalized_gene_profiles_filtered_gfp_feat = normalized_gene_profiles_filtered_gfp.select(
            [c for c in normalized_gene_profiles_filtered_gfp.columns if "Metadata_" in c or "GFP" in c]
        )
        print(normalized_gene_profiles_filtered_gfp_feat.shape)
        if valid != "":
            validator = BiologicalValidator("../data/processed/llm_configs/compartment_rules.yaml", use_go=True)
            # Validate features
            print("Validating features...")
            results_df = validate_feature_set(
                [feat for feat in normalized_gene_profiles_filtered_gfp_feat.columns if "Metadata_" not in feat], 
                validator, show_progress=True
            )
            invalid_feats = results_df[results_df["validation_status"]=="INVALID"]["feature_name"].to_list()
            normalized_gene_profiles_filtered_gfp_feat = normalized_gene_profiles_filtered_gfp_feat.drop(invalid_feats)
            print(normalized_gene_profiles_filtered_gfp_feat.shape)

        xrfm_feat_list, xrfm_pred_list, xrfm_class_list = [], [], []
        for allele in tqdm(normalized_gene_profiles_filtered_gfp_feat["Metadata_gene_allele"].unique()):
            if allele.lower() == gene.lower():
                continue
            normalized_gene_profiles_filtered_gfp_var = normalized_gene_profiles_filtered_gfp_feat.filter(
                (pl.col("Metadata_refvar_gfp_adj_classify").str.contains(allele))
            )
            normalized_gene_profiles_filtered_gfp_var_feat_sel = select_features(normalized_gene_profiles_filtered_gfp_var.to_pandas()).copy()
            xrfm_feat_df, xrfm_pred_df, xrfm_class_res_df = experimental_runner(
                normalized_gene_profiles_filtered_gfp_var_feat_sel,
                feat_type="GFP",
                classifier_type=classifier_type,
                adaptive_reg=False
            )
            xrfm_feat_list.append(xrfm_feat_df)
            xrfm_pred_list.append(xrfm_pred_df)
            xrfm_class_list.append(xrfm_class_res_df)

        xgb_feat_df_all = pd.concat(xrfm_feat_list, axis=0)
        xgb_pred_df_all = pd.concat(xrfm_pred_list, axis=0)
        xgb_class_df_all = pd.concat(xrfm_class_list, axis=0)

        xgb_feat_df_all.to_parquet(f"../data/interim/large_files/{gene}/{classifier_type}_feat_importance_all_alleles_featsel_{valid}_perVar.parquet")
        xgb_pred_df_all.to_parquet(f"../data/interim/large_files/{gene}/{classifier_type}_preds_all_alleles_featsel_{valid}_perVar.parquet")
        xgb_class_df_all.to_parquet(f"../data/interim/large_files/{gene}/{classifier_type}_class_info_all_alleles_featsel_{valid}_perVar.parquet")

    # run_classification("f9", "xrfm", "valid")
    # run_classification("ccm2", "xrfm", "valid")
    return


@app.cell
def _(pl):
    classifier_dict = {
        "ccm2": {
            "xgb_feat_df": pl.read_parquet("../data/interim/large_files/ccm2/xgb_feat_importance_all_alleles_featsel_perVar.parquet"),
            "xgb_pred_df": pl.read_parquet("../data/interim/large_files/ccm2/xgb_preds_all_alleles_featsel_perVar.parquet"),
            "xgb_valid_feat_df": pl.read_parquet("../data/interim/large_files/ccm2/xgb_feat_importance_all_alleles_featsel_valid_perVar.parquet"),
            "xgb_valid_pred_df": pl.read_parquet("../data/interim/large_files/ccm2/xgb_preds_all_alleles_featsel_valid_perVar.parquet"),
            "xrfm_feat_df": pl.read_parquet("../data/interim/large_files/ccm2/xrfm_feat_importance_all_alleles_featsel_perVar.parquet"),
            "xrfm_pred_df": pl.read_parquet("../data/interim/large_files/ccm2/xrfm_preds_all_alleles_featsel_perVar.parquet"),
            "xrfm_valid_feat_df": pl.read_parquet("../data/interim/large_files/ccm2/xrfm_feat_importance_all_alleles_featsel_valid_perVar.parquet"),
            "xrfm_valid_pred_df": pl.read_parquet("../data/interim/large_files/ccm2/xrfm_preds_all_alleles_featsel_valid_perVar.parquet"),
        },
        "f9": {
            "xgb_feat_df": pl.read_parquet("../data/interim/large_files/f9/xgb_feat_importance_all_alleles_featsel_perVar.parquet"),
            "xgb_pred_df": pl.read_parquet("../data/interim/large_files/f9/xgb_preds_all_alleles_featsel_perVar.parquet"),
            "xgb_valid_feat_df": pl.read_parquet("../data/interim/large_files/f9/xgb_feat_importance_all_alleles_featsel_valid_perVar.parquet"),
            "xgb_valid_pred_df": pl.read_parquet("../data/interim/large_files/f9/xgb_preds_all_alleles_featsel_valid_perVar.parquet"),
            "xrfm_feat_df": pl.read_parquet("../data/interim/large_files/f9/xrfm_feat_importance_all_alleles_featsel_perVar.parquet"),
            "xrfm_pred_df": pl.read_parquet("../data/interim/large_files/f9/xrfm_preds_all_alleles_featsel_perVar.parquet"),
            "xrfm_valid_feat_df": pl.read_parquet("../data/interim/large_files/f9/xrfm_feat_importance_all_alleles_featsel_valid_perVar.parquet"),
            "xrfm_valid_pred_df": pl.read_parquet("../data/interim/large_files/f9/xrfm_preds_all_alleles_featsel_valid_perVar.parquet"),
        }
    }
    return (classifier_dict,)


@app.cell
def _(calculate_auroc_per_classifier, classifier_dict, np, pd, pl, tqdm):
    allele_auroc_two_genes_df = pd.DataFrame()
    for gene in ["f9","ccm2"]: #, 
        for classifier in ["xgb", "xrfm"]: ##
            for valid in ["", "valid_"]:
                gene_clf_df = classifier_dict[gene][f"{classifier}_{valid}pred_df"]
                allele_auroc_df = pd.DataFrame(
                    index=[x for x in gene_clf_df["Metadata_Gene_Allele"].unique()],
                          # [x for x in classifier_dict["ccm2"]["xgb_pred_df"]["Metadata_Gene_Allele"].unique()],
                    columns=["AUROC", "Classifier", "Valid_Feat"]
                )
                for allele in tqdm(gene_clf_df["Metadata_Gene_Allele"].unique()):
                    xgb_pred_df_var = gene_clf_df.filter(pl.col("Metadata_Gene_Allele")==allele).to_pandas()
                    allele_auroc_df.loc[allele, "AUROC"] = np.mean(calculate_auroc_per_classifier(xgb_pred_df_var))
                    allele_auroc_df.loc[allele, "Classifier"] = classifier
                    allele_auroc_df.loc[allele, "Valid_Feat"] = (valid != "")

                allele_auroc_two_genes_df = pd.concat([
                    allele_auroc_two_genes_df, allele_auroc_df.reset_index()
                ], axis=0, ignore_index=True)
    return (allele_auroc_two_genes_df,)


@app.cell
def _(allele_auroc_two_genes_df, plt, sns):
    allele_auroc_two_genes_df["Gene"] = allele_auroc_two_genes_df["index"].apply(lambda x: x.split("_")[0])
    allele_auroc_two_genes_df["Classifier-Feature"] = allele_auroc_two_genes_df["Classifier"].apply(lambda x: "XGBoost" if x=="xgb" else "xRFM") \
                                            + "-" + allele_auroc_two_genes_df["Valid_Feat"].apply(lambda x: "Pruned" if x else "Full")
    fig, ax = plt.subplots(1,1,figsize=(5,4))
    sns.violinplot(
        data=allele_auroc_two_genes_df,
        x="Gene",
        y="AUROC",
        hue="Classifier-Feature",
        palette="Dark2",
        cut=0,
        ax=ax
    )
    return


@app.cell
def _(mo):
    mo.md(r"""## Feature Importance Analysis""")
    return


@app.cell
def _(allele_auroc_two_genes_df, classifier_dict, np, pd, pl, plt, sns):
    def feature_importance_analysis(classifier, top_feat_num=5):
        all_feat_df = classifier_dict["f9"][f"{classifier}_feat_df"]

        xgb_feat_df_all_f9_feat_mean = all_feat_df.group_by("Group2").agg(
            pl.col([c for c in all_feat_df.columns if not c.startswith('Metadata_') and c not in ['Group1', 'Group2']]).mean()
        ).with_columns(
            pl.concat_str([pl.lit("F9"), pl.col("Group2").str.split('_').list.get(-1)], separator="-").alias("Allele")
        ).drop("Group2","__index_level_0__").to_pandas().set_index("Allele")
    
        # Create comparison dataframe
        comparison_df = pd.concat([
            xgb_feat_df_all_f9_feat_mean.loc[allele,:].sort_values(ascending=False).head(top_feat_num) for allele in xgb_feat_df_all_f9_feat_mean.index
        ], axis=1)
    
        # Sort by sum of importances
        comparison_df['sum'] = comparison_df.sum(axis=0)
        comparison_df = comparison_df.sort_values('sum', ascending=False).drop('sum', axis=1)
    
        # Take top 30 for visualization
        comparison_df_top = comparison_df #.head(30)
    
        # Create heatmap
        fig_, ax_ = plt.subplots(figsize=(30, 16))
    
        # Replace 0 with NaN for grey color
        heatmap_data = comparison_df_top.copy()
        index = allele_auroc_two_genes_df[(allele_auroc_two_genes_df["Gene"]=="F9")&(allele_auroc_two_genes_df["Classifier"]=="xgb")&(~allele_auroc_two_genes_df["Valid_Feat"])].sort_values(
            "AUROC", ascending=False
        )["index"].apply(lambda x : x.replace("_", "-")).unique()
        heatmap_data = heatmap_data.loc[:,index].replace(0, np.nan)
    
        # Create heatmap with annotations
        sns.heatmap(
            heatmap_data.T,
            # annot=True,
            # fmt='.3f',
            cmap='YlOrRd',
            cbar_kws={'label': 'Mean Feature Importance'},
            ax=ax_,
            linewidths=0.05,
            linecolor='lightgrey',
            mask=heatmap_data.T.isna(),  # Mask NaN values to show as grey
            vmin=0,
            vmax=comparison_df_top.max().max()
        )
    
        ## Add grey cells for missing features
        # for i, classifier in enumerate(list(xgb_feat_df_all_f9_feat_mean.index)):
        #     for j, feature in enumerate(comparison_df_top.index):
        #         if pd.isna(heatmap_data.loc[feature, classifier]):
        #             # ax.add_patch(plt.Rectangle((j, i), 1, 1, fill=True, color='lightgrey', zorder=2))
        #             ax.text(j + 0.5, i + 0.5, 'N/A', ha='center', va='center', fontsize=10)
    
        ax_.set_title(f'Feature Importance Comparison: {classifier} (Top {top_feat_num} Features from Each)', fontsize=14, fontweight='bold')
        ax_.set_xlabel('CellProfiler Features', fontsize=12)
        ax_.set_ylabel('Gene Allele', fontsize=12)
        plt.xticks(rotation=45, ha='right')
        plt.yticks(rotation=0, ha='right')
        plt.tight_layout()
    
        # Display the plot
        # plt.gcf()
        plt.show()

    feature_importance_analysis("xgb")
    feature_importance_analysis("xgb_valid")
    return


@app.cell
def _(allele_auroc_two_genes_df, pl, select_features, tqdm):
    test_gene = "f9"
    normalized_gene_profiles_filtered_gfp = pl.read_parquet(f"../data/raw/large_files/{test_gene}/gfp_filtered_var_mad_sc_cp_profiles.parquet") 
    normalized_gene_profiles_filtered_gfp_feat = normalized_gene_profiles_filtered_gfp.select(
        [c for c in normalized_gene_profiles_filtered_gfp.columns if "Metadata_" in c or "GFP" in c]
    )
    index = allele_auroc_two_genes_df[(allele_auroc_two_genes_df["Gene"]=="F9")&(allele_auroc_two_genes_df["Classifier"]=="xgb")&(~allele_auroc_two_genes_df["Valid_Feat"])].sort_values(
        "AUROC", ascending=False
    )["index"].apply(lambda x : x.replace("_", "-")).unique()

    xrfm_feat_list, xrfm_pred_list, xrfm_class_list = [], [], []
    for allele_f9 in tqdm([x.replace("-","_") for x in index][:10]):
        if allele_f9.lower() == test_gene.lower():
            continue
        normalized_gene_profiles_filtered_gfp_var = normalized_gene_profiles_filtered_gfp_feat.filter(
            (pl.col("Metadata_refvar_gfp_adj_classify").str.contains(allele_f9))
        )
        normalized_gene_profiles_filtered_gfp_var_feat_sel = select_features(normalized_gene_profiles_filtered_gfp_var.to_pandas()).copy()

        corr_mat = normalized_gene_profiles_filtered_gfp_var.select(
            [c for c in normalized_gene_profiles_filtered_gfp_var.columns if "GFP" in c]
        ).to_pandas().corr()
        # mo.plain(allele_f9, corr_mat["Cytoplasm_Correlation_RWC_DNA_GFP"].sort_values().head())
        print(allele_f9)
        print(corr_mat["Cytoplasm_Correlation_RWC_DNA_GFP"].sort_values().tail())
        # break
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

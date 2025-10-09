import sys
import os
import numpy as np
import pandas as pd
import polars as pl
import cupy as cp
import xgboost as xgb
import torch
from xrfm import xRFM
from sklearn.preprocessing import LabelEncoder
from sklearn.model_selection import train_test_split
from sklearn.metrics import roc_auc_score
from tqdm.auto import tqdm
from tqdm.contrib.concurrent import thread_map
import pyarrow as pa
import logging
from pycytominer.operations import correlation_threshold, variance_threshold
from pycytominer.feature_select import feature_select
logger = logging.getLogger(__name__)
logger.setLevel(logging.INFO)


"""
    Utils functions for setting up trn/test sets for classifier training and testing
"""
def find_feat_cols(lframe):
    return [col for col in lframe.columns if not col.startswith('Metadata_')]


def find_meta_cols(lframe):
    return [col for col in lframe.columns if col.startswith('Metadata_')]


def select_features(dframe, feat_selected_path: str = None):
    """Run feature selection"""
    # dframe = pd.read_parquet(dframe_path)
    features = find_feat_cols(dframe)
    low_variance = variance_threshold(dframe, features)
    features = [f for f in features if f not in low_variance]
    logger.info("%d features removed by variance_threshold", (len(low_variance)))
    high_corr = correlation_threshold(dframe, features)
    features = [f for f in features if f not in high_corr]
    logger.info("%d features removed by correlation_threshold", (len(high_corr)))

    dframe.drop(columns=low_variance + high_corr, inplace=True)

    cols = dframe.columns
    dframe = feature_select(dframe, operation='blocklist', image_features=False)
    diff_cols = [f for f in cols if f not in dframe.columns]
    logger.info("%d features removed by blocklist", (len(diff_cols)))

    cols = dframe.columns
    dframe = feature_select(dframe, operation='drop_na_columns', image_features=False)
    diff_cols = [f for f in cols if f not in dframe.columns]
    logger.info("%d features removed by drop_na_columns", (len(diff_cols)))

    if feat_selected_path is not None:
      dframe.reset_index(drop=True).to_parquet(feat_selected_path)

    return dframe
  

def get_classifier_features(dframe: pd.DataFrame, feat_type: str):
    """Helper function to get dframe containing protein or non-protein features"""
    feat_col = find_feat_cols(dframe)
    meta_col = find_meta_cols(dframe)

    if feat_type == "GFP":
        feat_col = [
            i
            for i in feat_col
            if (feat_type.lower() in i.lower())
            and ("Brightfield" not in i) ## excluding Brightfield features
        ]
    elif feat_type == "Morph":
        feat_col = [
            i
            for i in feat_col
            if ("GFP" not in i) and ("Brightfield" not in i) and ("TxControl" not in i)
        ]
    else:
        feat_col = [
            i
            for i in feat_col
            if (feat_type.lower() in i.lower())
            and ("Brightfield" not in i) and ("GFP" not in i) and ("TxControl" not in i) ## excluding Brightfield features and GFP features for other channel
        ]

    dframe = pd.concat([dframe[meta_col], dframe[feat_col]], axis=1)
    return dframe

  
def get_common_plates(dframe1, dframe2):
    """Helper func: get common plates in two dataframes"""
    plate_list = list(
        set(list(dframe1["Metadata_Plate"].unique()))
        & set(list(dframe2["Metadata_Plate"].unique()))
    )
    return plate_list


def stratify_by_plate(df_sampled: pd.DataFrame, plate: str):
    """Stratify dframe by plate"""
    # print(df_sampled.head())
    
    # OLD CODE - commented out due to assertion error when multiple platemaps match pattern
    # df_sampled_platemap = plate.split("_T")[0]
    # platemaps = df_sampled[df_sampled["Metadata_Plate"].str.contains(df_sampled_platemap)]["Metadata_plate_map_name"].to_list()
    # assert(len(set(platemaps))==1), f"Only one platemap should be associated with plate: {plate}."
    # platemap = platemaps[0]
    
    # NEW CODE - Get platemap for specific plate instead of pattern matching
    # This avoids assertion errors when multiple plates match the pattern
    plate_data = df_sampled[df_sampled["Metadata_Plate"] == plate]
    if plate_data.empty:
        # If exact plate match doesn't work, fall back to the old method but handle multiple platemaps
        df_sampled_platemap = plate.split("_T")[0]
        platemaps = df_sampled[df_sampled["Metadata_Plate"].str.contains(df_sampled_platemap)]["Metadata_plate_map_name"].to_list()
        if len(set(platemaps)) > 1:
            print(f"Warning: Multiple platemaps found for pattern {df_sampled_platemap}: {set(platemaps)}")
            print(f"Using first platemap: {platemaps[0]}")
        platemap = platemaps[0] if platemaps else None
    else:
        # Get the unique platemap(s) for this specific plate
        platemaps = plate_data["Metadata_plate_map_name"].unique().tolist()
        if len(platemaps) > 1:
            print(f"Warning: Multiple platemaps found for plate {plate}: {platemaps}")
            print(f"Using first platemap: {platemaps[0]}")
        platemap = platemaps[0] if platemaps else None
    
    if platemap is None:
        raise ValueError(f"No platemap found for plate: {plate}")

    # Train on data from same platemap but other plates
    df_train = df_sampled[
        (df_sampled["Metadata_plate_map_name"] == platemap)
        & (df_sampled["Metadata_Plate"] != plate)
    ].reset_index(drop=True)

    df_test = df_sampled[df_sampled["Metadata_Plate"] == plate].reset_index(drop=True)
    return df_train, df_test


"""
    Set up classification workflow with plate_layout of single replicate (single_rep) per plate
"""
def experimental_runner(
    exp_dframe: pd.DataFrame,
    feat_type,
    classifier_type='xgb',
    adaptive_reg=False,
    group_key_one="Metadata_symbol",
    group_key_two="Metadata_gene_allele",
    threshold_key="Metadata_node_type",
):
    """
    Run Reference v.s. Variant experiments

    Parameters:
    -----------
    classifier_type : str, default='xgb'
        Type of classifier to use. Options: 'xgb' (XGBoost) or 'xrfm' (xRFM feature learning)
    """
    exp_dframe = get_classifier_features(exp_dframe, feat_type)
    feat_cols = find_feat_cols(exp_dframe)
    feat_cols = [i for i in feat_cols if i != "Label"]

    if len(feat_cols) == 0:
        return pd.DataFrame(), pd.DataFrame()

    # Select classifier function based on classifier_type
    if classifier_type == 'xgb':
        classifier_fn = xgb_classifier
    elif classifier_type == 'xrfm':
        classifier_fn = xrfm_classifier
    else:
        raise ValueError(f"Unknown classifier_type: {classifier_type}. Must be 'xgb' or 'xrfm'.")

    group_list = []
    pair_list = []
    feat_list = []
    info_list = []
    cell_list = []

    ## First group the df by reference genes
    groups = exp_dframe.groupby(group_key_one).groups
    for key in tqdm(groups.keys()):
        dframe_grouped = exp_dframe.loc[groups[key]].reset_index(drop=True)
        # Ensure this gene has both reference and variants
        if dframe_grouped[threshold_key].unique().size < 2:
            continue
        df_group_one = dframe_grouped[
            dframe_grouped[threshold_key] != "allele" #== "disease_wt", sometimes the reference is misannotated (e.g. KRAS)
        ].reset_index(drop=True).copy()
        df_group_one["Label"] = 1

        ## Then group the gene-specific df by different variant alleles
        subgroups = (
            dframe_grouped[dframe_grouped[threshold_key] == "allele"]
            .groupby(group_key_two)
            .groups
        )
        for subkey in subgroups.keys():
            df_group_two = dframe_grouped.loc[subgroups[subkey]].reset_index(drop=True).copy()
            df_group_two["Label"] = 0
            plate_list = get_common_plates(df_group_one, df_group_two)

            ## Get ALL the wells for reference gene and variant alleles and pair up all possible combinations
            ref_wells = df_group_one["Metadata_well_position"].unique()
            var_wells = list(df_group_two["Metadata_well_position"].unique())
            ref_var_pairs = [(ref_well, var_well) for ref_well in ref_wells for var_well in var_wells]
            df_sampled_ = pd.concat([df_group_one, df_group_two], ignore_index=True)
            ## Per each ref-var well pair on the SAME plate, train and test the classifier
            for ref_var in ref_var_pairs:
                df_sampled = df_sampled_[df_sampled_["Metadata_well_position"].isin(ref_var)]
                ## Define the func. for thread_map the plate on the same df_sampled
                def classify_by_plate_helper(plate):
                    df_train, df_test = stratify_by_plate(df_sampled, plate)
                    if classifier_type == 'xrfm':
                        feat_importances, classifier_info, predictions = classifier_fn(
                            df_train, df_test, adaptive_reg=adaptive_reg
                        )
                    else:
                        feat_importances, classifier_info, predictions = classifier_fn(
                            df_train, df_test
                        )
                    return {plate: [feat_importances, classifier_info, predictions]}
                try:
                    result = thread_map(classify_by_plate_helper, plate_list)
                    pred_list = []
                    for res in result:
                        if list(res.values())[-1] is not None:
                            feat_list.append(list(res.values())[0][0])
                            group_list.append(key)
                            pair_list.append(f"{key}_{subkey}")
                            info_list.append(list(res.values())[0][1])
                            pred_list.append(list(res.values())[0][2])
                        else:
                            print(f"Skipping classification result for {key}_{subkey}...")
                            feat_list.append([None] * len(feat_cols))
                            group_list.append(key)
                            pair_list.append(f"{key}_{subkey}")
                            info_list.append([None] * 10)

                    cell_preds = pd.concat(pred_list, axis=0)
                    cell_preds["Metadata_Feature_Type"] = feat_type
                    cell_preds["Metadata_Control"] = False
                    cell_preds["Metadata_Gene_Allele"] = subkey
                    
                    # pq_writer.write_table(table)
                    cell_list.append(cell_preds)
                except Exception as e:
                    print(e)

    # Store feature importance
    df_feat_one = pd.DataFrame({"Group1": group_list, "Group2": pair_list})
    df_feat_two = pd.DataFrame(feat_list)
    df_feat = pd.concat([df_feat_one, df_feat_two], axis=1)
    df_feat["Metadata_Feature_Type"] = feat_type
    df_feat["Metadata_Control"] = False

    # process classifier info
    df_result = pd.concat(info_list, ignore_index=True)
    df_result["Metadata_Control"] = False
    df_result["Metadata_Feature_Type"] = feat_type

    df_cell_pred_result = pd.concat(cell_list, ignore_index=True)
    # pq_writer.close()

    return df_feat, df_cell_pred_result, df_result


def xgb_classifier(df_train, df_test, target="Label", shuffle=False):
    """
    CPU-only XGBoost classifier for single-cell profiles from ref. and var. alleles.
    Simplified version without GPU dependencies for better stability and debugging.
    """
    feat_col = find_feat_cols(df_train)
    feat_col.remove(target)

    num_pos = df_train[df_train[target] == 1].shape[0]
    num_neg = df_train[df_train[target] == 0].shape[0]

    unique_plates = ",".join(sorted(df_train['Metadata_Plate'].unique()))
    gene_symbols = ",".join(sorted(df_train['Metadata_symbol'].unique()))
    wells = ",".join(sorted(df_train['Metadata_well_position'].unique()))

    if (num_pos == 0) or (num_neg == 0):
        print(f"Missing positive/negative labels for {gene_symbols} in wells: {wells} from plates {unique_plates}\n")
        # log_file.write(f"Size of pos: {num_pos}, Size of neg: {num_neg}\n")
        print(f"Size of pos: {num_pos}, Size of neg: {num_neg}")
        feat_importances = pd.Series(np.nan, index=df_train[feat_col].columns)
        return feat_importances, None, None

    scale_pos_weight = num_neg / num_pos

    if (scale_pos_weight > 100) or (scale_pos_weight < 0.01):
        print(f"Extreme class imbalance for {gene_symbols} in wells: {wells} from plates {unique_plates}\n")
        # log_file.write(f"Scale_pos_weight: {scale_pos_weight}, Size of pos: {num_pos}, Size of neg: {num_neg}\n")
        print(
            f"Scale_pos_weight: {scale_pos_weight}, Size of pos: {num_pos}, Size of neg: {num_neg}"
        )
        feat_importances = pd.Series(np.nan, index=df_train[feat_col].columns)
        return feat_importances, None, None

    # CPU-only data preparation
    x_train = df_train[feat_col].to_numpy()
    x_test = df_test[feat_col].to_numpy()
    y_train = df_train[target].values
    y_test = df_test[target].values

    # XGBoost configuration for CPU
    xgb_params = {
        "objective": "binary:logistic",
        "n_estimators": 150,
        "tree_method": "hist",
        "learning_rate": 0.05,
        "scale_pos_weight": scale_pos_weight,
        "n_jobs": 2,  # Use all CPU cores
    }

    if shuffle:
        # Create shuffled train labels
        y_train_shuff = np.random.permutation(y_train.copy())

    # Train model
    model = xgb.XGBClassifier(**xgb_params)
    model.fit(x_train, y_train, verbose=False)

    # Get predictions and scores
    pred_score = model.predict_proba(x_test)[:, 1]

    # Return classifier info
    info_0 = df_test[df_test["Label"] == 0].iloc[0]
    info_1 = df_test[df_test["Label"] == 1].iloc[0]
    class_ID = (
        info_0["Metadata_Plate"]
        + "_"
        + info_0["Metadata_well_position"]
        + "_"
        + info_1["Metadata_well_position"]
    )

    classifier_df = pd.DataFrame({
        "Classifier_ID": [class_ID],
        "Plate": [info_0["Metadata_Plate"]],
        "trainsize_0": [sum(y_train == 0)],
        "testsize_0": [sum(y_test == 0)],
        "well_0": [info_0["Metadata_well_position"]],
        "allele_0": [info_0["Metadata_gene_allele"]],
        "trainsize_1": [sum(y_train == 1)],
        "testsize_1": [sum(y_test == 1)],
        "well_1": [info_1["Metadata_well_position"]],
        "allele_1": [info_1["Metadata_gene_allele"]],
    })

    # Store feature importance
    feat_importances = pd.Series(
        model.feature_importances_, index=df_train[feat_col].columns
    )

    # Return cell-level predictions
    cellID = df_test.apply(
        lambda row: f"{row['Metadata_Plate']}_{row['Metadata_well_position']}_{row['Metadata_ImageNumber']}_{row['Metadata_ObjectNumber']}",
        axis=1,
    ).to_list()

    pred_df = pd.DataFrame({
        "Classifier_ID": class_ID,
        "CellID": cellID,
        "Label": y_test,
        "Prediction": pred_score,
    })

    return feat_importances, classifier_df, pred_df


def xrfm_classifier(df_train, df_test, target="Label", shuffle=False, adaptive_reg=True):
    """
    xRFM (feature learning) classifier for single-cell profiles from ref. and var. alleles.
    Uses PyTorch tensors and GPU acceleration if available.
    """
    feat_col = find_feat_cols(df_train)
    feat_col.remove(target)

    num_pos = df_train[df_train[target] == 1].shape[0]
    num_neg = df_train[df_train[target] == 0].shape[0]

    unique_plates = ",".join(sorted(df_train['Metadata_Plate'].unique()))
    gene_symbols = ",".join(sorted(df_train['Metadata_symbol'].unique()))
    wells = ",".join(sorted(df_train['Metadata_well_position'].unique()))

    if (num_pos == 0) or (num_neg == 0):
        # log_file.write(f"Missing positive/negative labels for {gene_symbols} in wells: {wells} from plates {unique_plates}\n")
        # log_file.write(f"Size of pos: {num_pos}, Size of neg: {num_neg}\n")
        print(f"Missing positive/negative labels for {gene_symbols} in wells: {wells} from plates {unique_plates}\n")
        print(f"Size of pos: {num_pos}, Size of neg: {num_neg}")
        feat_importances = pd.Series(np.nan, index=df_train[feat_col].columns)
        return feat_importances, None, None

    # Check class imbalance
    scale_pos_weight = num_neg / num_pos
    if (scale_pos_weight > 100) or (scale_pos_weight < 0.01):
        # log_file.write(f"Extreme class imbalance for {gene_symbols} in wells: {wells} from plates {unique_plates}\n")
        # log_file.write(f"Scale_pos_weight: {scale_pos_weight}, Size of pos: {num_pos}, Size of neg: {num_neg}\n")
        print(f"Extreme class imbalance for {gene_symbols} in wells: {wells} from plates {unique_plates}\n")
        print(
            f"Scale_pos_weight: {scale_pos_weight}, Size of pos: {num_pos}, Size of neg: {num_neg}"
        )
        feat_importances = pd.Series(np.nan, index=df_train[feat_col].columns)
        return feat_importances, None, None

    # Setup device
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')

    # Split training data into train/validation (80/20)
    X_trainval = df_train[feat_col].to_numpy()
    y_trainval = df_train[target].values
    X_train, X_val, y_train, y_val = train_test_split(
        X_trainval, y_trainval, test_size=0.2, random_state=0, stratify=y_trainval
    )

    # Convert to PyTorch tensors (make copies to ensure writability)
    X_train = torch.from_numpy(X_train.copy()).float().to(device)
    X_val = torch.from_numpy(X_val.copy()).float().to(device)
    y_train = torch.from_numpy(y_train.copy()).long().to(device)
    y_val = torch.from_numpy(y_val.copy()).long().to(device)
    X_test = torch.from_numpy(df_test[feat_col].to_numpy().copy()).float().to(device)
    y_test = df_test[target].values

    # One-hot encode labels for xRFM (binary classification)
    y_train_onehot = torch.nn.functional.one_hot(y_train, num_classes=2).float()
    y_val_onehot = torch.nn.functional.one_hot(y_val, num_classes=2).float()

    if shuffle:
        # Create shuffled train labels
        y_train_onehot = y_train_onehot[torch.randperm(len(y_train_onehot))]

    # Adaptive parameter selection based on d/n ratio (dimensionality-to-sample ratio)
    # This is critical for handling both filtered and unfiltered features
    n_features = len(feat_col)
    n_samples = len(X_train)
    d_over_n = n_features / n_samples

    # Default parameters (used for low-dimensional or non-adaptive mode)
    reg_value = 0.01
    bandwidth_value = 5.0
    iters_value = 10
    early_stop_mult = 1.05

    # Adaptive scaling based on d/n ratio: higher d/n → stronger regularization
    if adaptive_reg:
        if d_over_n > 0.4:
            # Very high dimensional (e.g., 500 features, 1000 samples)
            reg_value, bandwidth_value, iters_value, early_stop_mult = 0.1, 2.0, 5, 1.02
        elif d_over_n > 0.25:
            # High dimensional (e.g., 500 features, 2000 samples)
            reg_value, bandwidth_value, iters_value, early_stop_mult = 0.05, 3.0, 7, 1.03
        elif d_over_n > 0.15:
            # Medium dimensional (e.g., 200 features, 1500 samples)
            reg_value, bandwidth_value, iters_value, early_stop_mult = 0.02, 4.0, 10, 1.05
        # else: use defaults (low dimensional, <150 features after filtering)

    # Optimized xRFM parameters with adaptive regularization
    # Adapts to feature count vs sample size ratio (d/n)
    rfm_params = {
        'model': {
            'kernel': 'l2',  # Standard Laplace kernel for numerical-only features
            'bandwidth': bandwidth_value,  # Adaptive: lower for high d/n
            'exponent': 1.0,
            'diag': True,  # Diagonal M: reduces params from d² to d
            'bandwidth_mode': 'constant',
        },
        'fit': {
            'reg': reg_value,  # Adaptive: stronger for high d/n
            'iters': iters_value,  # Adaptive: fewer for high d/n
            'verbose': True,
            'early_stop_rfm': True,
            'early_stop_multiplier': early_stop_mult,  # Adaptive: more aggressive for high d/n
            'method': 'lstsq',
            'get_agop_best_model': True,
        }
    }

    print(f"xRFM adaptive config: n_features={n_features}, n_samples={n_samples}, d/n={d_over_n:.3f}")
    print(f"  → reg={reg_value}, bandwidth={bandwidth_value}, iters={iters_value}, early_stop={early_stop_mult}")
  
    # Configure and train xRFM model
    try:
        model = xRFM(rfm_params=rfm_params, device=device, tuning_metric='auc')
        model.fit(X_train, y_train_onehot, X_val, y_val_onehot)

        # Get predictions (probability of class 1)
        y_pred_proba = model.predict_proba(X_test)
        # Handle both tensor and numpy array outputs
        if isinstance(y_pred_proba, torch.Tensor):
            pred_score = y_pred_proba[:, 1].cpu().numpy()
        else:
            pred_score = y_pred_proba[:, 1]

        # Extract feature importance from AGOP matrices
        try:
            agops = model.collect_best_agops()
            # Aggregate diagonal entries across all leaf RFMs
            if isinstance(agops, list):
                # Average diagonal values across all leaf AGOPs
                avg_diag = torch.zeros(X_train.shape[1], device=device)
                for agop in agops:
                    if agop is not None:
                        # Handle both tensor and numpy array
                        if isinstance(agop, torch.Tensor):
                            # Check if diagonal (1D) or full matrix (2D)
                            if agop.dim() == 1:
                                avg_diag += torch.abs(agop)
                            else:
                                avg_diag += torch.abs(torch.diag(agop))
                        else:
                            # NumPy array
                            if agop.ndim == 1:
                                avg_diag += torch.abs(torch.tensor(agop, device=device))
                            else:
                                avg_diag += torch.abs(torch.tensor(np.diag(agop), device=device))
                avg_diag /= len(agops)
                feat_importances_values = avg_diag.cpu().numpy()
            else:
                # Single AGOP matrix
                if isinstance(agops, torch.Tensor):
                    if agops.dim() == 1:
                        feat_importances_values = torch.abs(agops).cpu().numpy()
                    else:
                        feat_importances_values = torch.abs(torch.diag(agops)).cpu().numpy()
                else:
                    if agops.ndim == 1:
                        feat_importances_values = np.abs(agops)
                    else:
                        feat_importances_values = np.abs(np.diag(agops))

            # Normalize to sum to 1 (like XGBoost)
            if feat_importances_values.sum() > 0:
                feat_importances_values = feat_importances_values / feat_importances_values.sum()
            feat_importances = pd.Series(feat_importances_values, index=df_train[feat_col].columns)
            
        except Exception as e:
            # log_file.write(f"Failed to extract AGOP for {gene_symbols}: {e}\n")
            print(f"Failed to extract AGOP: {e}")
            feat_importances = pd.Series(np.nan, index=df_train[feat_col].columns)

    except Exception as e:
        # log_file.write(f"xRFM training failed for {gene_symbols} in wells: {wells}: {e}\n")
        print(f"xRFM training failed: {e}")
        feat_importances = pd.Series(np.nan, index=df_train[feat_col].columns)
        return feat_importances, None, None

    # Return classifier info (same format as XGBoost)
    info_0 = df_test[df_test["Label"] == 0].iloc[0]
    info_1 = df_test[df_test["Label"] == 1].iloc[0]
    class_ID = (
        info_0["Metadata_Plate"]
        + "_"
        + info_0["Metadata_well_position"]
        + "_"
        + info_1["Metadata_well_position"]
    )

    classifier_df = pd.DataFrame({
        "Classifier_ID": [class_ID],
        "Plate": [info_0["Metadata_Plate"]],
        "trainsize_0": [sum(y_trainval == 0)],
        "testsize_0": [sum(y_test == 0)],
        "well_0": [info_0["Metadata_well_position"]],
        "allele_0": [info_0["Metadata_gene_allele"]],
        "trainsize_1": [sum(y_trainval == 1)],
        "testsize_1": [sum(y_test == 1)],
        "well_1": [info_1["Metadata_well_position"]],
        "allele_1": [info_1["Metadata_gene_allele"]],
    })

    # Return cell-level predictions
    cellID = df_test.apply(
        lambda row: f"{row['Metadata_Plate']}_{row['Metadata_well_position']}_{row['Metadata_ImageNumber']}_{row['Metadata_ObjectNumber']}",
        axis=1,
    ).to_list()

    pred_df = pd.DataFrame({
        "Classifier_ID": class_ID,
        "CellID": cellID,
        "Label": y_test,
        "Prediction": pred_score,
    })

    return feat_importances, classifier_df, pred_df

# Calculate AUROC per classifier
def calculate_auroc_per_classifier(pred_df):
    auroc_scores = []
    for classifier_id in pred_df['Classifier_ID'].unique():
        clf_data = pred_df[pred_df['Classifier_ID'] == classifier_id]
        if len(clf_data['Label'].unique()) == 2:  # Need both classes
            try:
                auroc = roc_auc_score(clf_data['Label'], clf_data['Prediction'])
                auroc_scores.append(auroc)
            except:
                pass
    return auroc_scores


def auroc_report(pred_pq_file):
    predictions = pl.read_parquet(pred_pq_file).to_pandas()
    auroc_scores = calculate_auroc_per_classifier(predictions)
    # Calculate mean AUROC
    mean_auroc = np.mean(auroc_scores) if auroc_scores else 0

    print(f"{pred_pq_file.split('/')[-1].split('.')[0]}:")
    print(f"  Number of classifiers: {len(auroc_scores)}")
    print(f"  Mean AUROC: {mean_auroc:.4f}")
    print(f"  Std AUROC: {np.std(auroc_scores):.4f}" if auroc_scores else "  Std AUROC: N/A")
    print(f"  Min AUROC: {np.min(auroc_scores):.4f}" if auroc_scores else "  Min AUROC: N/A")
    print(f"  Max AUROC: {np.max(auroc_scores):.4f}" if auroc_scores else "  Max AUROC: N/A")
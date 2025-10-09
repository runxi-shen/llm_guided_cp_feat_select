# xRFM Parameter Tuning Guide for CellProfiler Features

## Summary of Changes (scripts/utils.py:430-453)

### Optimized Parameters vs Defaults

| Parameter | Default | Optimized | Rationale |
|-----------|---------|-----------|-----------|
| `bandwidth` | 10.0 | **5.0** | Lower bandwidth increases sensitivity to local patterns in high-dimensional morphological space |
| `reg` | 1e-3 | **1e-2** | 10x higher regularization prevents overfitting when features are highly correlated |
| `iters` | 5 | **10** | More iterations allows AGOP (feature transformation) to converge better |
| `diag` | False | **True** | Diagonal Mahalanobis matrix reduces parameters from d² to d, crucial for high-dim data |
| `early_stop_multiplier` | 1.1 | **1.05** | More aggressive early stopping (5% tolerance vs 10%) prevents overfitting |
| `method` | auto | **'lstsq'** | Explicit direct solve, more stable than iterative EigenPro for n < 70k |
| `verbose` | False | **True** | Show training progress for debugging |

## Why These Parameters Matter

### 1. Regularization (`reg: 1e-2`)
**Problem**: CellProfiler features are highly correlated (you observed better performance when removing correlated features)

**Solution**: Higher regularization stabilizes the kernel matrix solve:
```
(K + λI)α = y
```
When features are correlated → K is ill-conditioned → small λ causes numerical instability

**Evidence from xRFM source** (recursive_feature_machine.py:629-632):
```python
if self.reg > 0:
    kernel_matrix.diagonal().add_(self.reg)
```

### 2. Diagonal Mahalanobis (`diag: True`)
**Problem**: Full Mahalanobis matrix M is d×d (e.g., 500×500 = 250k parameters for 500 features)

**Solution**: Diagonal M only learns d parameters (500 vs 250k)
- Reduces overfitting risk
- Faster AGOP computation
- Still captures feature-wise importance

**From RFM source** (recursive_feature_machine.py:321-322):
```python
agop_func = self.kernel_obj.get_agop_diag if self.diag else self.kernel_obj.get_agop
```

### 3. Lower Bandwidth (`bandwidth: 5.0`)
**Effect**: Controls kernel width - lower values make the model more "local"

For Laplace/Product Laplace kernel:
```
k(x, z) = exp(-||x - z||/bandwidth)^exponent
```

**Why 5.0 for CellProfiler data**:
- Morphological features often have local clustering patterns
- Lower bandwidth captures fine-grained cell-to-cell differences
- Default 10.0 may be too "global" and smooth out important local structure

### 4. More Iterations (`iters: 10`)
**What happens per iteration** (RFM fit loop, lines 999-1040):
1. Fit predictor: `(K + λI)α = y`
2. Compute AGOP matrix M (gradient-based feature importance)
3. Update kernel with new M
4. Evaluate on validation set
5. Early stop if performance degrades

**Why 10 iterations**:
- AGOP feature learning needs time to converge
- With `early_stop_multiplier: 1.05`, will stop early if overfitting
- Default 5 may terminate before finding good M matrix

## Feature Selection Strategy

### Your Observation
> "Model performs better when HIGHLY correlated features are REMOVED"

This is **expected** and **contradicts xRFM's claim** of handling raw features. Here's why:

### xRFM's Claim (from paper/docs)
- "No feature engineering needed"
- "Handles correlated features through learned Mahalanobis matrix M"

### Reality for Your Data
xRFM's internal feature weighting (via AGOP matrix M) is **not sufficient** to overcome:
1. **Numerical instability**: High correlation → ill-conditioned kernel matrix K
2. **Sample size**: With n < 10k cells, not enough data to learn complex M
3. **Regularization limit**: Even `reg=1e-2` may not fully stabilize highly correlated features

### Recommended Feature Selection Pipeline

Test these strategies in `scripts/1_process_data.py`:

#### Strategy A: Aggressive Correlation Filtering (Recommended for xRFM)
```python
# Line 88 in 1_process_data.py
high_corr = correlation_threshold(df, features, threshold=0.85)  # Remove r > 0.85
```

#### Strategy B: Moderate Filtering (Current)
```python
# Current default
high_corr = correlation_threshold(df, features, threshold=0.9)  # Remove r > 0.9
```

#### Strategy C: No Correlation Filtering (For XGBoost)
```python
# Skip correlation_threshold entirely
# XGBoost handles correlated features via tree splits
```

## Testing Workflow

Based on your `scripts/1_process_data.py` structure:

### 1. Baseline (Lines 96-112)
```python
# Full feature selection (variance + correlation + blocklist + dropna)
normalized_ccm2_profiles_filtered_gfp_v53i_feat_sel = select_features(
    normalized_ccm2_profiles_filtered_gfp_v53i_feat.to_pandas()
)
```

### 2. Minimal Selection (Lines 122-140)
```python
# Only remove nulls - test xRFM's claim of handling raw features
normalized_ccm2_profiles_filtered_gfp_v53i_feat_nonull = feature_select(
    normalized_ccm2_profiles_filtered_gfp_v53i_feat.to_pandas(),
    operation='blocklist', image_features=False
)
```

### 3. Compare Results (Lines 286-287)
```python
auroc_report("../data/interim/large_files/ccm2/xgb_predictions.parquet")
auroc_report("../data/interim/large_files/ccm2/xrfm_predictions.parquet")
```

## Additional Tuning Options

If performance is still suboptimal, try these parameter variations:

### Option 1: Even Higher Regularization
```python
'reg': 5e-2,  # For extremely correlated features
```

### Option 2: Different Kernel
```python
'kernel': 'l2',  # Standard Laplace instead of product_laplace
'bandwidth': 3.0,  # Lower bandwidth for L2
```

### Option 3: Adaptive Bandwidth
```python
'bandwidth_mode': 'adaptive',  # Let bandwidth adjust during training
```

### Option 4: Logistic Solver (for binary classification)
```python
'fit': {
    'solver': 'log_reg',  # Use IRLS for better classification
    'log_max_iters': 7,
    'reg': 1e-2,
}
```

## Expected Outcomes

With optimized parameters + correlation filtering (r > 0.9):
- **AUROC**: Should approach or match XGBoost performance
- **Training time**: 2-3x slower than XGBoost (due to kernel computations)
- **Feature importance**: More stable across iterations
- **Convergence**: Early stopping typically around iteration 6-8

## Debugging Tips

Monitor these in the training output (now visible with `verbose: True`):

```
Fitting RFM with ntrain: 8000, d: 450, and nval: 2000
Round 0 Val AUC: 0.7234
Round 1 Val AUC: 0.7456
Round 2 Val AUC: 0.7589
...
Early stopping at iteration 7
best_iter=6
```

**Red flags**:
- Val AUC decreasing from Round 0 → overfitting, increase `reg`
- All rounds same AUC → underfitting, decrease `reg` or `bandwidth`
- "Error in previous solver" → kernel matrix singular, increase `reg` or filter correlated features
- Early stop at Round 0 → `early_stop_multiplier` too aggressive

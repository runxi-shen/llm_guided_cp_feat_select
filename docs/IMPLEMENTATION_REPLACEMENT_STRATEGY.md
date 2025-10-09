# Feature Replacement + Pruning Strategy (IMPLEMENTED)

**Implementation: `4_iterative_feature_refinement.py`**

## Problem: Pruning-Only is Insufficient

Original approach only **removed** low-performing features:
```
Round 1: [MinIntensity, AreaShape, ...]  → Remove low AGOP
Round 2: [MinIntensity, AreaShape, ...]  → Still stuck with MinIntensity!
```

**Issue**: xRFM may have picked `MinIntensity` randomly in Round 1, but `MinIntensityEdge` (more interpretable, same correlation) exists in the original pool and was never tried.

## Solution: Two-Stage Filtering

### Stage 1: REPLACEMENT (Interpretability)
For each current feature, search **full original feature pool** for more interpretable alternatives:

```python
current_feature = "MinIntensity"
full_pool = ["MinIntensity", "MinIntensityEdge", "MinIntensityCenter", ...]

# Find correlated alternatives (r > 0.9)
alternatives = ["MinIntensityEdge", "MinIntensityCenter"]

# Ask LLM to rank by interpretability
llm_ranking = ["MinIntensityEdge", "MinIntensityCenter", "MinIntensity"]

# Conservative replacement: Only if alternative is safe
if llm_ranking[0] == "MinIntensityEdge" and agop("MinIntensityEdge") >= 0:
    REPLACE MinIntensity → MinIntensityEdge
```

**Safety check**: Only replace if alternative has:
- AGOP ≥ 0 (tried before and worked, OR never tried)
- High correlation (r > 0.9) with original feature
- LLM ranks it as more interpretable

### Stage 2: PRUNING (Performance)
Rank remaining features by **combined score**:

```python
combined_score = α * performance + (1-α) * interpretability

where:
  performance = normalized_agop_score
  interpretability = spatial_specificity_bonus
  α = 0.6 (default: 60% performance, 40% interpretability)
```

**Interpretability heuristics**:
- Features with spatial qualifiers (`Edge`, `Center`, `Border`): +0.8
- Generic features (`Whole`, `Integrated`): +0.3
- Default: +0.5

## Example Execution

```
ROUND 1:
  Train: [MinIntensity, AreaShape_Area, Texture_Variance, ...]
  AGOP:  [0.08,          0.15,            0.05,              ...]

  STAGE 1 - REPLACEMENT:
    MinIntensity → MinIntensityEdge (LLM ranked higher, AGOP=0 → safe)

  STAGE 2 - PRUNING:
    Combined scores:
      - MinIntensityEdge: 0.6*(0.08/0.15) + 0.4*0.8 = 0.64
      - AreaShape_Area:   0.6*(0.15/0.15) + 0.4*0.5 = 0.80
      - Texture_Variance: 0.6*(0.05/0.15) + 0.4*0.5 = 0.40  ← REMOVE

ROUND 2:
  Train: [MinIntensityEdge, AreaShape_Area, ...] (now using better feature!)
  AGOP:  [0.12,               0.15,            ...]  ← Improved!
```

## Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `performance_weight` | 0.6 | Balance performance (0.6) vs interpretability (0.4) |
| `corr_threshold` | 0.9 | Minimum correlation to consider alternatives |
| `reduction_rate` | 0.8 | Keep 80% of features each round |
| `min_features` | 50 | Stop early if reached |

## Usage

```bash
export ANTHROPIC_API_KEY="your_key"

python 4_iterative_feature_refinement.py \
  --data-path ../data/interim/large_files/ccm2/ccm2_V53I_feat_nonnull.csv \
  --max-rounds 3 \
  --performance-weight 0.6 \
  --corr-threshold 0.9 \
  --reduction-rate 0.8
```

## Output Files

1. **`refined_features.json`** - Final feature list (both replaced + pruned)
2. **`refinement_history.csv`** - Round-by-round summary
3. **`refinement_history_detailed.json`** - Full details including:
   - Which features were replaced
   - Why they were replaced
   - AGOP scores before/after

## Expected Benefits

### Interpretability
- ✅ Prefers spatially-specific features (`MinIntensityEdge` > `MinIntensity`)
- ✅ Selects biologically meaningful measurements
- ✅ Replaces generic features with specific alternatives

### Performance
- ✅ Conservative replacement ensures no performance degradation
- ✅ Combined scoring balances both objectives
- ✅ Iterative refinement allows features to prove themselves

## Tuning Guidelines

### Prioritize Performance (α = 0.8)
```bash
--performance-weight 0.8  # 80% AGOP, 20% interpretability
```
Use when: AUROC is critical, interpretability is secondary

### Prioritize Interpretability (α = 0.4)
```bash
--performance-weight 0.4  # 40% AGOP, 60% interpretability
```
Use when: Need explainable features for downstream analysis

### Balanced (α = 0.6) - Recommended
```bash
--performance-weight 0.6  # Default
```
Use when: Want both good performance AND interpretable features

## Validation

Compare against baseline:

```python
# Baseline: pycytominer feature selection
select_features(df, feat_selected_path)  # → ~150 features

# LLM-guided refinement
iterative_feature_refinement(...)  # → ~150 features (but more interpretable!)
```

**Success criteria**:
1. AUROC ≥ baseline (performance maintained)
2. More features with spatial qualifiers (interpretability improved)
3. Fewer redundant/generic features

## Visualization

Use `5_evaluate_refinement.py` to visualize:
- AUROC comparison (refined vs original)
- Feature composition (spatial specificity distribution)
- Replacement history (what was swapped and why)

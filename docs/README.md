# LLM-Guided CellProfiler Feature Selection

**Objective:** Use LLMs to select biologically interpretable features from CellProfiler data while maintaining xRFM prediction performance.

---

## Quick Start

```bash
# Run iterative feature refinement
cd scripts
export ANTHROPIC_API_KEY="your_key"

python 4_iterative_feature_refinement.py \
  --data-path ../data/interim/large_files/ccm2/ccm2_V53I_feat_nonnull.csv \
  --max-rounds 3 \
  --performance-weight 0.6

# Visualize results
pixi run marimo edit 5_evaluate_refinement.py
```

---

## Methodology

### Two-Stage Feature Refinement

**STAGE 1: REPLACEMENT** - Find more interpretable alternatives
- For each feature, search full original pool for correlated alternatives (r > 0.9)
- LLM ranks alternatives by biological informativeness
- Conservative replacement: only if alternative AGOP ≥ 0

**STAGE 2: PRUNING** - Remove low-value features
- Combined score = 0.6 × performance + 0.4 × interpretability
- Keep top N features by combined score

### Key Innovation

Unlike traditional feature selection (prune only), this approach **replaces** features with more interpretable alternatives:

```
Round 1: Train with MinIntensity (generic)
         → Replace with MinIntensityEdge (spatially specific)

Round 2: Train with MinIntensityEdge
         → Better AGOP + more interpretable!
```

---

## Scripts

| Script | Purpose |
|--------|---------|
| `1_process_data.py` | Main analysis: XGBoost vs xRFM comparison |
| `2_feat_learning_xrfm.py` | xRFM training examples |
| `4_iterative_feature_refinement.py` | **LLM-guided refinement** |
| `5_evaluate_refinement.py` | Interactive evaluation dashboard |
| `utils.py` | Core functions (`xrfm_classifier`, `experimental_runner`) |

---

## Documentation

- **[xRFM Parameter Tuning Guide](xRFM_PARAMETER_TUNING_GUIDE.md)** - Optimize xRFM for high-dimensional data
- **[Replacement Strategy](IMPLEMENTATION_REPLACEMENT_STRATEGY.md)** - How replacement + pruning works
- **[Biological Rules Guide](biological_rules_guide.md)** - Phase 1 validation rules
- **[Adding Custom Rules](adding_custom_rules.md)** - Extend validation logic

---

## Parameters

### Iterative Refinement

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--max-rounds` | 3 | Number of train → refine cycles |
| `--reduction-rate` | 0.8 | Keep 80% of features each round |
| `--min-features` | 50 | Stop early if reached |
| `--performance-weight` | 0.6 | Balance performance (60%) vs interpretability (40%) |
| `--corr-threshold` | 0.9 | Correlation threshold for finding alternatives |

### xRFM Training (Adaptive)

Automatically adjusts based on d/n ratio (see `utils.py`):

| d/n Ratio | Scenario | reg | bandwidth | iters |
|-----------|----------|-----|-----------|-------|
| > 0.4 | Unfiltered (500 features, 1000 samples) | 0.1 | 2.0 | 5 |
| 0.25-0.4 | High-dim (500 features, 2000 samples) | 0.05 | 3.0 | 7 |
| 0.15-0.25 | Medium (200 features, 1500 samples) | 0.02 | 4.0 | 10 |
| < 0.15 | Filtered (<150 features) | 0.01 | 5.0 | 10 |

---

## Success Metrics

**Performance**: AUROC ≥ baseline (no degradation)

**Interpretability**:
- ✅ More features with spatial qualifiers (Edge/Center/Border)
- ✅ LLM-curated for biological meaning
- ✅ Reduced redundancy (fewer highly correlated features)

---

## Environment

**Package Manager:** Pixi

**Key Dependencies:**
- `xrfm[cu12]>=0.3.6` - Feature learning model
- `anthropic>=0.69.0` - LLM API
- `marimo>=0.16.5` - Interactive notebooks
- `pycytominer>=1.3.0` - Feature selection utilities

```bash
pixi install
pixi run marimo edit scripts/1_process_data.py
```

---

## Citation

Based on:
- **xRFM**: "Accurate, scalable, and interpretable feature learning models" (arXiv:2508.10053)
- **CellProfiler**: https://cellprofiler.org/

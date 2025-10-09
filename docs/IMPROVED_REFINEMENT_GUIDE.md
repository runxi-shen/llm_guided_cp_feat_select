# Improved Iterative Feature Refinement Guide

## Overview

The improved feature refinement script (`scripts/4_improved_iterative_refinement.py`) combines the best elements from previous implementations with new biological validation and performance-aware decision logic.

## Key Features

### 1. **Pre-computed Correlation Matrix**
- Computes correlation matrix once at the start
- O(1) lookups instead of O(n²) per iteration
- Significant performance improvement for large feature sets

### 2. **Biological Validation Integration**
- Uses Phase 1 validation rules from `biological_rules.py`
- Validates compartment-channel compatibility
- Three validation statuses:
  - **VALID**: Biologically sensible
  - **SUSPICIOUS**: Unusual but possible
  - **INVALID**: Biologically impossible

### 3. **LLM-Guided Ranking**
- Ranks correlated features by interpretability
- Prioritizes spatial specificity and biological meaning
- Fallback to AGOP ranking on LLM failure

### 4. **Performance-Aware Replacement**
- Three performance thresholds:
  - **SAFE (>70%)**: Safe to replace
  - **ACCEPTABLE (>50%)**: Replace if invalid
  - **SEVERE (<50%)**: Keep with warning
- Prevents harmful replacements

### 5. **Warning System**
- Tracks invalid-but-necessary features
- Provides explanation features (most correlated valid feature)
- Clear warning labels in output

## Feature Decision Statuses

| Status | Meaning | Action |
|--------|---------|--------|
| `VALID` | Valid, best alternative | KEEP |
| `IMPROVED` | Valid → more interpretable valid | REPLACE |
| `FIXED` | Invalid → valid alternative | REPLACE |
| `BEST_EFFORT` | Invalid → better alternative | REPLACE |
| `INVALID_WARNING` | Invalid, no good alternative | KEEP (with warning) |
| `REMOVED` | Pruned in final stage | N/A |

## Workflow

### Phase 1: Initial Training
```
1. Train xRFM on ALL features
2. Extract AGOP importance scores
3. Filter features with AGOP > threshold (default: 0.01)
4. Sort by AGOP (highest first)
```

### Phase 2: Feature Validation (Top-Down)
For each feature (ranked by AGOP):

```python
# Step A: Biological Validation
is_valid = validate_biological_rules(feature)

# Step B: Find Correlated Alternatives
correlated = find_correlated_features(feature, corr_matrix, threshold=0.9)

# Step C: LLM Ranking (if alternatives exist)
if correlated:
    ranked = llm_rank_cluster([feature] + correlated)
    best_alternative = ranked[0]

# Step D: Decision Logic
if best_alternative == feature:
    if is_valid:
        KEEP(feature, status="VALID")
    else:
        KEEP(feature, status="INVALID_WARNING")

elif is_valid:
    # Current is valid
    if alt_agop >= feat_agop * 0.7:
        REPLACE(feature → alternative, status="IMPROVED")
    else:
        KEEP(feature, status="VALID")  # Too much perf drop

else:
    # Current is invalid
    if alt_is_valid and alt_agop >= feat_agop * 0.7:
        REPLACE(feature → alternative, status="FIXED")
    elif alt_agop >= feat_agop * 0.5:
        REPLACE(feature → alternative, status="BEST_EFFORT")
    else:
        KEEP(feature, status="INVALID_WARNING")  # >50% drop
```

### Phase 3: Final Pruning
```
1. Apply replacements
2. Rank by status priority: VALID > IMPROVED > FIXED > BEST_EFFORT > INVALID_WARNING
3. Keep top N features (based on reduction_rate)
```

## Usage

### Basic Usage

```bash
python scripts/4_improved_iterative_refinement.py \
    --data-path data/interim/large_files/ccm2/processed_data.parquet \
    --output-dir data/processed/feature_refinement \
    --max-rounds 3 \
    --min-features 50
```

### Advanced Options

```bash
python scripts/4_improved_iterative_refinement.py \
    --data-path data/raw/features.parquet \
    --output-dir results/refinement \
    --config-path data/processed/llm_configs/compartment_rules.yaml \
    --max-rounds 5 \
    --reduction-rate 0.8 \
    --min-features 100 \
    --corr-threshold 0.9 \
    --agop-threshold 0.01 \
    --no-go  # Disable GO validation (faster)
```

### Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--data-path` | *required* | Path to input data (CSV or Parquet) |
| `--output-dir` | `data/processed/feature_refinement` | Output directory |
| `--config-path` | `data/processed/llm_configs/compartment_rules.yaml` | Biological rules config |
| `--max-rounds` | 3 | Maximum refinement rounds |
| `--reduction-rate` | 0.8 | Keep 80% of features each round |
| `--min-features` | 50 | Minimum features to retain |
| `--corr-threshold` | 0.9 | Correlation threshold (Pearson r) |
| `--agop-threshold` | 0.01 | AGOP threshold for initial filtering |
| `--no-go` | False | Disable Gene Ontology validation |

## Output Files

### 1. `refined_features.json`
```json
{
  "features": ["Nuclei_Intensity_MeanIntensity_DNA", ...],
  "count": 50,
  "rounds": 3
}
```

### 2. `refinement_history.csv`
| round | features_before | features_after | replacements | warnings | converged |
|-------|----------------|----------------|--------------|----------|-----------|
| 1 | 500 | 400 | 25 | 5 | False |
| 2 | 400 | 320 | 18 | 3 | False |
| 3 | 320 | 256 | 12 | 2 | False |

### 3. `feature_decisions.csv`
| feature | status | action | replacement | agop_before | agop_after | biological_validation | validation_reason | num_alternatives |
|---------|--------|--------|-------------|-------------|------------|---------------------|-------------------|------------------|
| Nuclei_Intensity_Mean_Mito | FIXED | REPLACE | Cytoplasm_Intensity_Mean_Mito | 0.85 | 0.82 | INVALID | Mito should NOT be in Nuclei | 5 |
| Cytoplasm_Intensity_Mean_DNA | INVALID_WARNING | KEEP | null | 0.78 | 0.78 | INVALID | DNA should be nuclear | 3 |

### 4. `feature_decisions.json`
Detailed JSON with full decision information including:
- LLM ranking
- Explanation features
- Full validation reasons

### 5. `summary_report.txt`
Human-readable summary with:
- Final feature count
- Status distribution
- History table
- Warning details

## Example Output

```
================================================================================
ITERATIVE FEATURE REFINEMENT
================================================================================
Starting features: 1250

================================================================================
ROUND 1/3
================================================================================
Training xRFM on 1250 features, 50000 samples...
Filtered: 1250 → 850 features (AGOP > 0.01)

Validating 850 features...
Processing features: 100%|████████████████| 850/850 [05:23<00:00]

============================================================
ROUND 1 SUMMARY
============================================================
Replacements: 45
Warnings: 12
Features after decisions: 850
Pruned: 850 → 680 features

================================================================================
ROUND 2/3
================================================================================
[...]

================================================================================
REFINEMENT COMPLETE
================================================================================
Final features: 500

Status Distribution:
  BEST_EFFORT: 23
  FIXED: 67
  IMPROVED: 102
  INVALID_WARNING: 8
  VALID: 300

History:
   round  features_before  features_after  replacements  warnings  converged
0      1              850             680            45        12      False
1      2              680             544            38         9      False
2      3              544             500            28         8      False
```

## Performance Considerations

### Memory Usage
- Correlation matrix: ~8MB per 1000 features
- For 10,000 features: ~800MB

### Runtime
- Initial correlation: ~30s per 10,000 features
- xRFM training: depends on sample size (2-10 min)
- Validation per feature: ~0.1s (with LLM), 0.001s (without)

### Optimization Tips
1. **Use `--no-go`** for faster validation (rule-based only)
2. **Higher `--agop-threshold`** to reduce features early
3. **Lower `--corr-threshold`** to find fewer alternatives
4. **Smaller `--max-rounds`** for quick testing

## Biological Validation

### Valid Examples
```
✓ Nuclei_Intensity_MeanIntensity_DNA
✓ Cytoplasm_Intensity_MeanIntensity_Mito
✓ Cells_Correlation_DNA_ER
✓ Nuclei_AreaShape_Area (morphological)
```

### Invalid Examples
```
✗ Nuclei_Intensity_MeanIntensity_Mito (Mito is cytoplasmic)
✗ Cytoplasm_Intensity_MeanIntensity_DAPI (DAPI is nuclear)
✗ Nuclei_Correlation_DNA_Mito (Mito not in nucleus)
```

### Warning Examples
```
⚠ Nuclei_Intensity_MeanIntensity_Actin (Nuclear actin is rare but possible)
⚠ Cytoplasm_Intensity_MeanIntensity_DNA (Mitochondrial DNA possible)
```

## Interpreting Results

### Good Refinement
- Most features: VALID or IMPROVED
- Few warnings: <5%
- Replacements: 10-20% per round
- Converges in 2-3 rounds

### Problematic Refinement
- Many warnings: >20%
- Few replacements: <5%
- Doesn't converge: all rounds exhausted

### Troubleshooting

**Issue: Too many INVALID_WARNING features**

Solution:
- Lower `--corr-threshold` to find more alternatives (e.g., 0.85)
- Increase `--agop-threshold` to filter low-value features early
- Review biological rules - may need updates for your experiment

**Issue: Too many replacements cause performance drop**

Solution:
- Increase performance threshold in code (SAFE = 0.8 instead of 0.7)
- Lower `--corr-threshold` to be more selective
- Review LLM rankings - may be preferring interpretability over performance

**Issue: LLM ranking failures**

Solution:
- Check API key and rate limits
- Fallback to AGOP ranking is automatic
- Consider smaller cluster sizes (modify MAX_CLUSTER_SIZE)

## Integration with Phase 1 & 2

### Phase 1: Biological Rules
- Import: `from biological_rules import BiologicalValidator`
- Config: `data/processed/llm_configs/compartment_rules.yaml`
- See: `docs/biological_rules_guide.md`

### Phase 2: xRFM Training
- Import: `from utils import xrfm_classifier`
- AGOP scores: Gradient-based feature importance
- See: `docs/xRFM_PARAMETER_TUNING_GUIDE.md`

### Phase 3: LLM Guidance (This Implementation)
- Model: `claude-3-7-sonnet-latest`
- Ranking criteria: spatial specificity, interpretability
- See: `docs/IMPLEMENTATION_REPLACEMENT_STRATEGY.md`

## Next Steps

After refinement:

1. **Evaluate Performance**
   ```bash
   python scripts/5_evaluate_refinement.py \
       --features data/processed/feature_refinement/refined_features.json \
       --data-path data/interim/large_files/ccm2/processed_data.parquet
   ```

2. **Review Warnings**
   - Check `summary_report.txt` for INVALID_WARNING features
   - Manually validate if they make sense for your experiment
   - Consider removing or replacing manually

3. **Re-train Final Model**
   ```python
   import json
   with open('data/processed/feature_refinement/refined_features.json') as f:
       refined_features = json.load(f)['features']

   # Train final xRFM
   final_model = train_xrfm(df_train[refined_features], df_test[refined_features])
   ```

## References

- **Biological Validation**: `docs/biological_rules_guide.md`
- **xRFM Training**: `docs/xRFM_PARAMETER_TUNING_GUIDE.md`
- **Replacement Strategy**: `docs/IMPLEMENTATION_REPLACEMENT_STRATEGY.md`
- **Gene Ontology**: http://geneontology.org/

## Support

For issues or questions:
1. Check existing docs in `docs/`
2. Review biological rules: `data/processed/llm_configs/compartment_rules.yaml`
3. Examine decision logs: `feature_decisions.csv`
4. Check LLM rankings in: `feature_decisions.json`

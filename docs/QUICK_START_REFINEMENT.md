# Quick Start: Feature Refinement

## TL;DR

```bash
# Set API key
export ANTHROPIC_API_KEY="your-api-key"

# Run refinement
python scripts/4_improved_iterative_refinement.py \
    --data-path data/interim/large_files/ccm2/processed_data.parquet \
    --output-dir results/refinement \
    --max-rounds 3 \
    --min-features 50

# Check results
cat results/refinement/summary_report.txt
```

## What It Does

1. **Trains xRFM** on your features → Gets importance scores (AGOP)
2. **Validates biology** → Checks if features make sense (e.g., no "mitochondria in nucleus")
3. **Finds alternatives** → Looks for correlated features that are more interpretable
4. **Decides smartly** → Replaces when safe, keeps with warning when necessary
5. **Iterates** → Repeats 3 times, reducing features each round

## Key Concepts

### Feature Statuses

- ✅ **VALID**: Good feature, keep it
- ⬆️ **IMPROVED**: Replaced with more interpretable version
- 🔧 **FIXED**: Invalid → valid replacement found
- 🤝 **BEST_EFFORT**: Invalid → better (but not perfect) replacement
- ⚠️ **INVALID_WARNING**: Invalid, but no good alternative exists

### Decision Logic

```
Is feature biologically valid?
├─ YES
│  ├─ LLM says keep → ✅ VALID (KEEP)
│  └─ LLM prefers alternative
│     ├─ Performance drop <30% → ⬆️ IMPROVED (REPLACE)
│     └─ Performance drop >30% → ✅ VALID (KEEP)
└─ NO
   ├─ Valid alternative exists
   │  ├─ Performance drop <30% → 🔧 FIXED (REPLACE)
   │  └─ Performance drop 30-50% → 🤝 BEST_EFFORT (REPLACE)
   └─ No good alternative
      └─ Performance drop >50% → ⚠️ INVALID_WARNING (KEEP)
```

## Example Decisions

### Example 1: Fixed Invalid Feature
```
Feature: Nuclei_Intensity_MeanIntensity_Mito
Status: FIXED
Action: REPLACE → Cytoplasm_Intensity_MeanIntensity_Mito

Reason: Mitochondria are cytoplasmic, not nuclear
AGOP: 0.85 → 0.82 (3% drop, safe)
```

### Example 2: Improved Valid Feature
```
Feature: Cells_Intensity_IntegratedIntensity_DNA
Status: IMPROVED
Action: REPLACE → Nuclei_Intensity_IntegratedIntensityEdge_DNA

Reason: Edge-specific is more interpretable than whole cell
AGOP: 0.76 → 0.74 (2% drop, safe)
```

### Example 3: Warning - Keep Invalid
```
Feature: Cytoplasm_Intensity_MeanIntensity_DAPI
Status: INVALID_WARNING
Action: KEEP

Reason: DAPI should be nuclear, but alternatives drop performance 60%
AGOP: 0.92 → 0.92 (no change)
Explanation: Correlated with Nuclei_Intensity_MeanIntensity_DAPI (0.95)
```

## Output Files

```
results/refinement/
├── refined_features.json          # Final feature list (USE THIS)
├── feature_decisions.csv          # All decisions (easy to review)
├── feature_decisions.json         # Detailed decisions with rankings
├── refinement_history.csv         # Round-by-round summary
└── summary_report.txt             # Human-readable report
```

## Common Commands

### Test Run (Fast)
```bash
python scripts/4_improved_iterative_refinement.py \
    --data-path data/sample.parquet \
    --output-dir test_output \
    --max-rounds 1 \
    --min-features 20 \
    --no-go  # Skip GO validation for speed
```

### Production Run
```bash
python scripts/4_improved_iterative_refinement.py \
    --data-path data/full_dataset.parquet \
    --output-dir results/final_refinement \
    --max-rounds 5 \
    --min-features 100 \
    --corr-threshold 0.9 \
    --agop-threshold 0.01
```

### Conservative (Keep More Features)
```bash
python scripts/4_improved_iterative_refinement.py \
    --data-path data/full_dataset.parquet \
    --output-dir results/conservative \
    --reduction-rate 0.9  # Keep 90% each round
    --min-features 200    # Higher minimum
```

### Aggressive (Fewer Features)
```bash
python scripts/4_improved_iterative_refinement.py \
    --data-path data/full_dataset.parquet \
    --output-dir results/aggressive \
    --reduction-rate 0.7  # Keep 70% each round
    --min-features 30     # Lower minimum
    --agop-threshold 0.05 # Filter more aggressively
```

## Interpreting the Summary Report

```
Status Distribution (final features):
  BEST_EFFORT: 23      # 23 features replaced with "good enough" alternatives
  FIXED: 67            # 67 invalid features fixed with valid replacements
  IMPROVED: 102        # 102 features upgraded to more interpretable versions
  INVALID_WARNING: 8   # 8 features kept despite being invalid (review these!)
  VALID: 300           # 300 features are good as-is
```

**Action Items:**
1. ✅ High VALID count → Good refinement
2. ⚠️ Check INVALID_WARNING features → May need manual review
3. 🎯 High FIXED/IMPROVED → Script worked well

## Troubleshooting

### LLM API Errors
```
Error: Set ANTHROPIC_API_KEY environment variable
```
**Fix:**
```bash
export ANTHROPIC_API_KEY="sk-ant-..."
```

### Rate Limit Errors
```
⏳ Rate limit. Waiting 2s...
```
**Fix:** Automatic retry with exponential backoff. If persistent:
- Lower `--corr-threshold` to reduce LLM calls
- Add delay between rounds

### Too Many Warnings
```
Status Distribution:
  INVALID_WARNING: 150  # Too many!
```
**Fix:**
```bash
# Option 1: Lower correlation threshold (find more alternatives)
--corr-threshold 0.85

# Option 2: Filter more aggressively upfront
--agop-threshold 0.05

# Option 3: Check biological rules (may need updates)
cat data/processed/llm_configs/compartment_rules.yaml
```

### Out of Memory
```
MemoryError: correlation matrix too large
```
**Fix:**
- Filter features before starting (remove low-variance features)
- Use smaller dataset for testing
- Increase system memory

## Next Steps

1. **Review Results**
   ```bash
   # Check summary
   cat results/refinement/summary_report.txt

   # Review warnings
   grep "INVALID_WARNING" results/refinement/feature_decisions.csv

   # Count by status
   cut -d',' -f2 results/refinement/feature_decisions.csv | sort | uniq -c
   ```

2. **Use Refined Features**
   ```python
   import json
   import pandas as pd

   # Load refined features
   with open('results/refinement/refined_features.json') as f:
       refined_features = json.load(f)['features']

   # Load data
   df = pd.read_parquet('data/full_dataset.parquet')

   # Use only refined features
   df_refined = df[refined_features + ['Label']]
   ```

3. **Evaluate Performance**
   ```bash
   # Compare before/after
   python scripts/5_evaluate_refinement.py \
       --original data/full_dataset.parquet \
       --refined results/refinement/refined_features.json
   ```

## Performance Tips

- **Small dataset?** Use `--no-go` to skip GO validation (~10x faster)
- **Large feature set?** Increase `--agop-threshold` to filter early
- **Want more alternatives?** Lower `--corr-threshold` to 0.85
- **Want fewer LLM calls?** Increase `--corr-threshold` to 0.95

## Further Reading

- **Full Guide**: `docs/IMPROVED_REFINEMENT_GUIDE.md`
- **Biological Rules**: `docs/biological_rules_guide.md`
- **Replacement Strategy**: `docs/IMPLEMENTATION_REPLACEMENT_STRATEGY.md`
- **xRFM Details**: `docs/xRFM_PARAMETER_TUNING_GUIDE.md`

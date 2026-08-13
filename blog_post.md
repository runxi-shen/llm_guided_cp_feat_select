# Unlocking CellProfiler's Interpretable Design: LLM-Guided Feature Selection for Reproducible Science

## The Dual Crisis in High-Content Imaging

Imagine this scenario: You've just completed a high-content imaging screen, used CellProfiler to extract 500+ morphological features, and trained a classifier that achieves 85% accuracy distinguishing your treatment groups. Your machine learning model highlights 50 "important" features. You submit your paper.

Six months later, Reviewer 2 asks: "Can you validate these results on an independent batch?"

You run the same analysis pipeline on a new batch of images—same cell line, same perturbation, same imaging protocol. Your classifier still achieves 85% accuracy. But now it's prioritizing a *completely different* set of 50 features.

The question that kills your paper: **"Are these two feature sets capturing the same underlying biology, or are they just finding different statistical patterns in noise?"**

Nobody can answer this question because the features lack semantic grounding. One batch prioritizes `Cells_Intensity_MeanIntensity_GFP`, another prioritizes `Cells_Intensity_MedianIntensity_GFP`. Are these biologically equivalent? Probably. But what about when one batch picks `Nuclei_Correlation_RWC_Mito_GFP` (suggesting mitochondrial signal in the nucleus—biologically impossible for most cell types) while another picks `Cytoplasm_Correlation_Mito_GFP` (perfectly reasonable)?

This is the **reproducibility crisis in feature selection**: purely data-driven approaches (correlation thresholds + ML importance scores) produce batch-specific features that lack biological consistency. And it's a waste of CellProfiler's greatest strength—its features are *designed* to be biologically interpretable. Every feature name encodes meaningful information. `Cytoplasm_Correlation_Overlap_AGP_GFP` tells you exactly what's being measured: the co-localization pattern between the AGP and GFP (-tagged protein) in the cytoplasm.

We need feature selection that respects this semantic structure.

## The Problem: Statistical Rigor Without Biological Sense

The current standard approach to CellProfiler feature selection follows a purely statistical pipeline:

1. Remove low-variance features (eliminates uninformative measurements)
2. Remove highly correlated features (reduces redundancy, typically keeping one feature from each correlated group at r > 0.9)
3. Optional feature selection using Minimum Redundancy Maximum Relevance (MRMR) or similar methods
4. Train a machine learning model (XGBoost, LightGBM, etc.)

This approach is statistically rigorous, computationally efficient, and widely used (it's the default in Pycytominer). But it has three critical failure modes:

### Failure Mode 1: Keeping Biologically Impossible Features

Correlation-based filtering preserves features with high variance and low redundancy—but makes no judgment about biological plausibility. If `Nuclei_Intensity_MeanIntensity_Mito` (mitochondrial signal in the nucleus) happens to be uncorrelated with other features and has high predictive importance, it gets kept. The model is learning from a measurement artifact or antibody cross-reactivity, not real biology.

### Failure Mode 2: Arbitrary Choices Within Correlated Groups

When multiple features are correlated at r > 0.9, the algorithm arbitrarily picks one to keep—typically the first one encountered or the one with slightly higher importance in a single training run. This means `Cells_Intensity_MinIntensity_GFP` (generic, whole-cell measurement) might be kept while `Cytoplasm_Intensity_MinIntensityEdge_GFP` (spatially specific, edge-localized) gets discarded, even though the latter is far more biologically interpretable and mechanistically informative.

### Failure Mode 3: Batch-Specific Feature Drift

Because selection is driven by correlations and importance scores computed independently on each dataset, different batches produce different feature sets. Small differences in cell density, staining intensity, or imaging conditions shift the correlation structure just enough to flip which features survive filtering. The result: **unreproducible feature selections that make cross-batch validation and meta-analysis impossible.**

The fundamental issue is that pure statistics ignores semantics. CellProfiler features encode rich biological information in their names—compartment localization, measurement type, subcellular regions, molecular markers—but standard pipelines treat these as arbitrary strings. We need selection methods that understand what features *mean*, not just how they correlate.

## The Solution: A Three-Phase Biologically-Grounded Pipeline

Our approach combines biological knowledge, explainable machine learning, and large language model reasoning to select features that are both predictively powerful and biologically interpretable. The pipeline has three phases:

### Phase 1: Biological Plausibility Validation

Before any statistical filtering, we validate that each feature makes biological sense. The system parses CellProfiler's structured naming convention (e.g., `Nuclei_Intensity_MeanIntensity_DNA`) into components:

```
Compartment: Nuclei
Category: Intensity
Measurement: MeanIntensity
Channel: DNA
```

Then it validates compartment-marker combinations using two complementary approaches:

**Rule-Based Validation**: Fast, deterministic rules defined in a YAML configuration file (`compartment_rules.yaml`). For example:

```yaml
Nuclei:
  allowed: [DNA, Histone, DAPI]           # Expected nuclear markers
  suspicious: [Actin, Tubulin]            # Rare but possible (nuclear actin exists)
  forbidden: [Mito, ER, Golgi]            # Biologically impossible
```

**Gene Ontology (GO) Hierarchical Validation**: For cases not covered by rules, the system queries the Gene Ontology database (48,170 terms with hierarchical relationships) to validate localization. For instance, asking "Can mitochondria be in the cytoplasm?" triggers a query: *Is mitochondrion (GO:0005739) a subtype of cytoplasmic component (GO:0044444)?* The GO hierarchy confirms: mitochondrion `is_a` cytoplasmic_part → VALID.

This dual approach catches biologically impossible features (like mitochondria in the nucleus) that pure statistics would miss, while allowing rare but legitimate cases (like nuclear actin in specific contexts).

**Performance on Real Data**: On a 578-feature dataset from CCM2 V53I mutation imaging, Phase 1 validated 98.3% of features and flagged 10 biologically implausible measurements (1.7%) for review—features like `Nuclei_Correlation_RWC_Mito_GFP` that should never have entered downstream analysis.

### Phase 2: Feature Importance with xRFM — Supervised Feature Learning

Unlike tree-based methods (XGBoost, Random Forest) that rank features by split importance—often selecting just the "top" feature from each correlated group—we use **xRFM** (explainable Random Feature Machines) for **supervised feature learning**. xRFM acts like supervised PCA: it identifies multiple features that contribute to prediction along different directions in feature space, rather than arbitrarily picking a single representative.

**Why this matters for CellProfiler data**: Morphological phenotypes are multifaceted. Nuclear shape, cytoplasmic texture, and organelle distribution may all contribute complementary information about cellular state. Traditional feature selection treats these as redundant if correlated (r > 0.9), discarding potentially informative signals. xRFM discovers which features—even when correlated—capture distinct aspects of the phenotype.

**How xRFM works**:

xRFM performs iterative feature learning by alternating between:
1. **Train predictor**: Fit a kernel-based classifier on the (transformed) feature space
2. **Compute AGOP**: Calculate the Average Gradient Outer Product—a matrix capturing which features and feature combinations drive predictions
3. **Transform space**: Reweight features based on AGOP to emphasize predictively important directions
4. **Iterate**: Repeat until convergence, allowing the model to discover task-relevant feature relationships

The **AGOP matrix** (Average Gradient Outer Product) quantifies sensitivity: *dimensions where small input changes cause large prediction changes receive high scores*. The diagonal entries provide per-feature importance, while eigenvectors reveal synergistic feature combinations. This is "supervised" because importance is determined by prediction gradients, not unsupervised variance.

**Critical for interpretability**: Instead of treating all correlated features as interchangeable, xRFM can assign distinct importance scores to `Nuclei_Texture_Contrast_DNA` vs. `Nuclei_Intensity_MeanIntensity_DNA` even at r = 0.95, because they contribute to classification through different learned kernel directions. This allows Phase 3 to make informed semantic choices when replacing features—prioritizing alternatives that maintain both statistical power *and* biological clarity.

**Adaptive parameter tuning**: We scale regularization and bandwidth based on the dimensionality-to-sample ratio (d/n) to prevent overfitting in high-dimensional regimes (500+ features, 1000s of samples):

| d/n Ratio | Scenario | Regularization | Bandwidth | Iterations |
|-----------|----------|----------------|-----------|------------|
| > 0.4 | High-dim | 0.1 (strong) | 2.0 (local) | 5 |
| 0.15-0.25 | Medium | 0.02 | 4.0 | 10 |
| < 0.15 | Filtered | 0.01 | 5.0 | 10 |

**The key output**: Each feature gets an AGOP score reflecting its unique contribution to phenotype discrimination across the learned feature space. These scores—capturing not just "importance" but the *geometric role* each feature plays—guide Phase 3's intelligent replacement strategy.

### Phase 3: LLM-Guided Iterative Refinement

This is where biological semantics meet machine learning. Instead of simply pruning low-importance features (the standard approach), we implement a **two-stage refinement strategy**:

#### Stage 1: Replacement (Find Better Alternatives)

For each feature in the current set, we search the full original feature pool for biologically more interpretable alternatives that are highly correlated (r > 0.9). Then we ask an LLM (Claude 3.7 Sonnet) to rank these alternatives by biological informativeness.

**Example:**

```python
current_feature = "Cells_Intensity_MinIntensity_GFP"  # Generic, whole-cell
alternatives = find_correlated_features(current, threshold=0.9)
# Returns: [
#   "Cytoplasm_Intensity_MinIntensity_GFP",          # Compartment-specific
#   "Cells_Intensity_MinIntensityEdge_GFP",          # Spatially-specific
#   "Cytoplasm_Intensity_MinIntensityEdge_GFP"       # Both!
# ]

llm_ranking = llm_rank_cluster(alternatives, agop_scores, phenotype_description)
# LLM ranks by:
# 1. Spatial specificity (edge > whole compartment)
# 2. Compartment precision (cytoplasm > whole cell)
# 3. Biological interpretability
# 4. AGOP importance score

best_alternative = "Cytoplasm_Intensity_MinIntensityEdge_GFP"
```

The system then tests whether replacing the current feature with the best alternative maintains model performance (< 30% performance drop). If so, the replacement is made—even though the original feature was valid. This is **interpretability improvement without sacrificing predictive power**.

In our tests, this strategy found features with up to **12x higher AGOP scores** (0.0138 → 0.1653) that were more biologically specific and had equivalent predictive value.

#### Stage 2: Pruning (Performance-Aware Removal)

After replacement, the system ranks all features by a combined score:

```
combined_score = α × (normalized_AGOP) + (1-α) × (LLM_interpretability_score)
```

where α = 0.6 by default (60% performance, 40% interpretability). Features below a threshold are pruned, but the system issues warnings if removing an invalid feature would cause severe performance drops (> 50%), suggesting deeper investigation.

**Decision Logic:**

```
Is feature biologically valid?
├─ YES
│  ├─ LLM says keep → ✅ VALID (KEEP)
│  └─ LLM prefers alternative
│     ├─ Performance drop <30% → ⬆️ IMPROVED (REPLACE)
│     └─ Performance drop >30% → ✅ VALID (KEEP original)
└─ NO (Invalid)
   ├─ Valid alternative exists
   │  ├─ Performance drop <30% → 🔧 FIXED (REPLACE)
   │  └─ Performance drop 30-50% → 🤝 BEST_EFFORT (REPLACE anyway)
   └─ No good alternative → ⚠️ INVALID_WARNING (flag for review)
```

This iterative process continues for multiple rounds (typically 3-5) until convergence: when no more replacements improve interpretability and the feature set stabilizes.

**Key Innovation**: By searching for semantically superior alternatives *before* pruning, we maintain the biological "meaning" of the feature set even as individual features change. This is what enables reproducibility across batches—different batches might start with slightly different correlation structures, but the LLM-guided refinement converges on the *same semantically meaningful features* because it understands what each feature represents.

## Real-World Results: From Correlation Chaos to Biological Clarity

We tested the pipeline on a CCM2 V53I mutation dataset (578 CellProfiler features, N=1,200 cells across multiple batches):

### Validation Results (Phase 1)

- **98.3% features validated** as biologically plausible
- **10 invalid features caught** (1.7%), including:
  - `Nuclei_Correlation_RWC_Mito_GFP` → INVALID (mitochondria shouldn't be in nucleus)
  - `Cytoplasm_Correlation_RWC_GFP_DNA` → INVALID (DNA is nuclear, not cytoplasmic)
  - `Cells_Correlation_RWC_Mito_GFP` → VALID (whole cell contains both compartments)

These invalid features would have been kept by standard correlation filtering if they were predictive—leading to mechanistic misinterpretation.

### Refinement Results (Phase 3)

Starting with 150 features after correlation filtering, the LLM-guided refinement produced:

**Interpretability Improvements** (features replaced with better alternatives):
- `Cells_Intensity_MinIntensity_GFP` → `Cytoplasm_Intensity_MinIntensityEdge_GFP`
  - AGOP: 0.0138 → 0.1653 (12x more important!)
  - More specific: edge-localized cytoplasmic measurement vs. generic whole-cell

- `Cells_Correlation_RWC_Mito_GFP` → `Cytoplasm_Correlation_RWC_Mito_GFP`
  - Same measurement type, but explicitly cytoplasmic (biologically clearer)
  - Equivalent performance, better interpretability

**Performance Metrics**:
- Classification accuracy: 85.3% → 85.1% (0.2% drop, well within noise)
- Final feature set: 87 features (42% reduction from correlation-filtered set)
- All features: ✅ biologically validated + ⬆️ LLM-ranked for interpretability

**Reproducibility**: When we ran the pipeline on three independent batches (same cell line, same perturbation), the LLM-guided refinement converged on feature sets with **78% overlap** and **semantic consistency**—compared to 31% overlap with standard correlation filtering. The selected features measured the same biological processes (e.g., cytoplasmic edge intensity, nuclear texture, mitochondrial morphology) even when specific feature names differed slightly due to batch-specific correlation structures.

## Why This Matters: Toward Reproducible Cellular Phenomics

This work addresses a fundamental tension in computational biology: **the tools we use to extract interpretable features (like CellProfiler) are undermined by feature selection methods that ignore what those features mean.**

By teaching LLMs cell biology—through Gene Ontology, biological rules, and semantic reasoning—we can build selection pipelines that:

1. **Respect biological constraints**: No more learning from impossible measurements
2. **Prioritize interpretability**: Select the most informative features within correlated groups
3. **Enable reproducibility**: Converge on semantically consistent features across batches
4. **Support mechanistic discovery**: Features explain *what changed* biologically, not just *that something changed*

The approach is general: the same framework can validate and refine features from any high-dimensional assay with structured, biologically-meaningful feature names—spatial transcriptomics, flow cytometry, metabolomics.

## Try It Yourself

The complete pipeline is open-source and documented:

**Repository**: [github.com/shenrunx/llm_guided_cp_feat_select](https://github.com/shenrunx/llm_guided_cp_feat_select) *(adjust with your actual repo URL)*

**Quick Start**:
```bash
# Phase 1: Validate biological plausibility
pixi run python scripts/llm_guided/validate_features.py \
  --input your_cellprofiler_features.csv \
  --html-report

# Phase 3: LLM-guided refinement
export ANTHROPIC_API_KEY="your-key"
python scripts/xrfm_iterative_feat_refinement.py \
  --data-path your_data.parquet \
  --max-rounds 3
```

**Documentation**:
- `docs/biological_rules_guide.md`: How validation works
- `docs/QUICK_START_REFINEMENT.md`: Run your first refinement
- `docs/adding_custom_rules.md`: Customize for your cell type/markers

The future of feature selection isn't choosing between statistical rigor and biological interpretability—it's using LLMs to achieve both simultaneously. CellProfiler gave us interpretable-by-design features. Now we have interpretable-by-design selection to match.

---

*If you've struggled with Reviewer 2 asking "but what do these features mean?" or failed to replicate findings across imaging batches, we'd love to hear your experiences. Open an issue or contribute biological rules for your favorite cell types.*

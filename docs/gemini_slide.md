Generate a 20-slide presentation on LLM-guided feature refinement for CellProfiler data analysis. Use a cyberpunk/coding aesthetic with light backgrounds, broad-color accents, saria fonts for code/data, and minimal illustrations.

  ---

  ## PRESENTATION DATA & CONTENT

  ### SLIDE 1: TITLE
  - Title: "LLM-GUIDED FEATURE REFINEMENT FOR CELLPROFILER PHENOTYPE CLASSIFICATION"
  - Subtitle: "Combining Biological Validation + xRFM + Claude AI for Interpretable Cell Imaging Analysis"
  - Presenter: [Your Name]
  - Lab: [Your Lab Name]
  - Date: [Current Date]
  - Style: Cyberpunk aesthetic, glitch effect on title, terminal prompt ">" before subtitle

  ### SLIDE 2: THE PROBLEM & SOLUTION

  **Problem:**
  - High-dimensional CellProfiler data: 1,000+ features per cell
  - Complex morphological measurements with redundancy
  - Manual feature selection is subjective
  - Biologically invalid features exist (e.g., "mitochondria in nucleus")
  - Performance vs interpretability trade-off
  - No systematic validation framework

  **Solution:**
  - Automated 3-Phase Pipeline:
    - Phase 1: Biological Rules Engine (compartment-channel validation)
    - Phase 2: xRFM Feature Learning (gradient-based importance)
    - Phase 3: LLM-Guided Refinement (interpretability scoring)
  - Key innovations: Validation + Performance-aware replacement + Warning system
  - Results: 497 → 280 features (-43%), AUROC maintained/improved

  ### SLIDE 3: ARCHITECTURE OVERVIEW

  **Pipeline Flow:**
  INPUT: CellProfiler Features (N=1250)
      ↓
  PHASE 1: BIOLOGICAL VALIDATION
  ├─ Rule-based compartment-channel check
  ├─ Gene Ontology hierarchy validation
  └─ Output: VALID/SUSPICIOUS/INVALID
      ↓
  PHASE 2: xRFM FEATURE LEARNING
  ├─ Gradient-based importance (AGOP)
  ├─ Adaptive regularization (d/n ratio)
  └─ Output: Feature importance scores
      ↓
  PHASE 3: LLM-GUIDED REFINEMENT
  ├─ Find correlated alternatives (r>0.9)
  ├─ Claude ranks by interpretability
  ├─ Performance-aware replacement
  └─ Warning system for invalid features
      ↓
  OUTPUT: Refined Feature Set (N=280)
  ✓ Biologically valid
  ✓ Performance maintained (+0.23% AUROC)
  ✓ Interpretable features prioritized

  ### SLIDE 4: PHASE 1 - BIOLOGICAL VALIDATION

  **Validation Logic:**
  - Rule-Based (YAML config):
    - Nuclei: {allowed: [DNA, DAPI], forbidden: [Mito, Golgi]}
    - Cytoplasm: {allowed: [Mito, ER, Actin], suspicious: [DNA]}
    - Cells (whole cell): {allowed: [all markers]}

  - Gene Ontology Hierarchy:
    - GO:0005739 (mitochondrion) is_a GO:0005737 (cytoplasm)
    - Validates localization relationships

  **Examples:**
  - ✓ VALID: Nuclei_Intensity_MeanIntensity_DNA (DNA is nuclear)
  - ⚠ SUSPICIOUS: Nuclei_Intensity_MeanIntensity_Actin (nuclear actin is rare)
  - ✗ INVALID: Nuclei_Intensity_MeanIntensity_Mito (mitochondria NOT nuclear)

  ### SLIDE 5: PHASE 2 - xRFM INTEGRATION

  **AGOP (Adaptive Gradient Of Prediction):**
  - Gradient-based feature importance
  - Measures impact on prediction probability
  - More robust than permutation importance

  **Adaptive Regularization:**
  - Dynamic tuning based on d/n ratio (d=features, n=samples)
  - High d/n (>0.4): reg=0.1, bandwidth=2.0, iters=5
  - Medium d/n (0.15-0.4): reg=0.02, bandwidth=4.0, iters=10
  - Low d/n (<0.15): reg=0.01, bandwidth=5.0, iters=10

  **Performance Metrics:**
  | Dataset | d/n | Val AUC | Time(s) |
  |---------|-----|---------|---------|
  | Full (497 feat) | 0.050 | 0.9900 | 0.8s |
  | Filtered (280) | 0.028 | 0.9923 | 0.6s |
  | Minimal (50) | 0.005 | 0.9845 | 0.3s |

  ### SLIDE 6: PHASE 3 - LLM-GUIDED REFINEMENT

  **Decision Logic Flow:**
  Feature (AGOP) → Biological validation
      ↓                           ↓
  VALID?                      INVALID?
      ↓                           ↓
  LLM ranks alternatives    LLM ranks alternatives
      ↓                           ↓
  Best = current?           Valid alt exists?
      ↓                           ↓
  KEEP(VALID)              REPLACE(FIXED)
  REPLACE(IMPROVED)        KEEP(⚠WARNING)

  **Performance Thresholds:**
  - SAFE (>70% AGOP): Safe to replace
  - ACCEPTABLE (>50%): Replace if invalid
  - SEVERE (<50%): Keep with warning

  **Example:**
  - Original: Nuclei_Intensity_Mean_Mito (INVALID)
  - Correlated (r>0.9): Cytoplasm_Intensity_Mean_Mito
  - LLM Ranking: Cytoplasm ranked #1 (more interpretable)
  - Decision: REPLACE (AGOP: 0.85→0.82, -3% ✓)
  - Result: FIXED

  ### SLIDE 7: ITERATIVE REFINEMENT PROCESS

  **3-Round Process:**

  | Round | Features | Replaced | Warnings | Val AUC |
  |-------|----------|----------|----------|---------|
  | Init  | 497      | -        | -        | 0.9900  |
  | R1    | 398      | 45       | 12       | 0.9908  |
  | R2    | 318      | 28       | 9        | 0.9915  |
  | R3    | 280      | 12       | 8        | 0.9923  |

  **Each Round:**
  1. Train xRFM (filter AGOP > 0.001)
  2. Validate biology
  3. LLM rank alternatives
  4. Replace/Prune (20% reduction per round)

  **Final Result:**
  - 280 features (43% reduction)
  - Converged: Feature set stabilized
  - Performance improved

  ### SLIDE 8: RESULTS - PERFORMANCE COMPARISON

  **Baseline vs Refined:**

  | Metric | Baseline (All) | Refined (LLM) | Change |
  |--------|----------------|---------------|---------|
  | Features | 497 | 280 | -43.7% |
  | AUROC | 0.9900 | 0.9923 | +0.23% |
  | AUPRC | 0.9734 | 0.9779 | +0.45% |
  | Training | 0.8s/round | 0.6s/round | -25% |

  **Status Distribution (Final 280 Features):**
  | Status | Count | % |
  |--------|-------|---|
  | VALID | 170 | 60.7% |
  | IMPROVED | 62 | 22.1% |
  | FIXED | 35 | 12.5% |
  | BEST_EFFORT | 5 | 1.8% |
  | ⚠ INVALID_WARNING | 8 | 2.9% |

  **Key Improvements:**
  - 43% fewer features → faster inference
  - Performance maintained/improved
  - 97% biologically validated
  - 22% improved for interpretability
  - Systematic warning system

  ### SLIDE 9: FEATURE STATUS BREAKDOWN

  **Category Examples:**

  **✓ VALID (170, 60.7%):**
  - Biologically correct + LLM says keep
  - Example: Nuclei_Intensity_MeanIntensity_DNA
  - Action: KEEP

  **⬆ IMPROVED (62, 22.1%):**
  - Valid → more interpretable alternative
  - Example: Cells_Intensity_Mean_GFP → Cytoplasm_Intensity_MeanEdge_GFP
  - Reason: Edge-specific more informative than whole cell
  - Action: REPLACE (AGOP: 0.76→0.74, -2%)

  **🔧 FIXED (35, 12.5%):**
  - Invalid → valid alternative found
  - Example: Nuclei_Intensity_Mean_Mito → Cytoplasm_Intensity_Mean_Mito
  - Reason: Mito is cytoplasmic, not nuclear
  - Action: REPLACE (AGOP: 0.85→0.82, -3%)

  **🤝 BEST_EFFORT (5, 1.8%):**
  - Invalid → better (not perfect) alternative
  - Performance drop <50%
  - Action: REPLACE with acknowledgment

  **⚠ INVALID_WARNING (8, 2.9%):**
  - Invalid, no good alternative exists
  - Example: Cytoplasm_Intensity_Mean_DAPI (all alternatives drop >50%)
  - Kept with warning + explanation feature
  - Action: KEEP + FLAG for manual review

  ### SLIDE 10: WARNING SYSTEM & INTERPRETABILITY

  **Warning Example:**
  - Feature: Cytoplasm_Intensity_MeanIntensity_DAPI
  - Status: INVALID_WARNING
  - Validation: INVALID - "DAPI should NOT be in Cytoplasm"
  - AGOP: 0.92 (high importance)
  - Alternatives: 3 found, all drop >50% performance
  - Decision: KEEP with warning
  - Explanation: Correlated with Nuclei_Intensity_Mean_DAPI (r=0.95), likely nuclear bleed-through
  - Action: Flagged for manual review, documented in warnings report

  **Interpretability Improvements:**

  **LLM Ranking Criteria (Priority Order):**
  1. Spatial specificity: Edge/Center > Whole compartment
  2. Measurement precision: Masked regions > General
  3. Biological meaning: Established markers > Novel metrics
  4. Phenotype value: Informative for classification

  **Achievements:**
  - 22% features replaced with more interpretable versions
  - Edge-specific features prioritized
  - Correlation features validated for biological relevance
  - Domain expert-aligned selection

  ### SLIDE 11: TECHNICAL IMPLEMENTATION

  **System Components:**

  **DATA LAYER:**
  - Input: CellProfiler CSV/Parquet (12k samples, 500 feat)
  - Storage: Pre-computed correlation matrix (O(1) lookup)
  - Cache: GO database (48k terms, 30-day cache)

  **VALIDATION ENGINE:**
  - biological_rules.py: Rule-based validation
  - go_fetcher.py: Gene Ontology hierarchy
  - feature_parser.py: Feature name parsing
  - compartment_rules.yaml: Config-driven rules

  **FEATURE LEARNING:**
  - xRFM (PyTorch): Gradient-based importance
  - Adaptive regularization: Dynamic d/n tuning
  - GPU acceleration: CUDA support

  **LLM REFINEMENT:**
  - API: Anthropic Claude 3.7 Sonnet
  - Prompt: Structured JSON schema (10 feat/cluster max)
  - Retry: Exponential backoff on rate limits
  - Fallback: AGOP ranking on LLM failure

  **OUTPUT:**
  - refined_features.json: Final feature list
  - feature_decisions.csv: Detailed audit trail
  - summary_report.txt: Human-readable summary
  - refinement_history.csv: Round-by-round metrics

  **Tech Stack:**
  - Python 3.11+, PyTorch, Pandas/NumPy
  - Anthropic API (Claude 3.7 Sonnet)
  - Pronto (GO ontology), scikit-learn

  **Performance:**
  - Correlation matrix: ~30s for 10k features (one-time)
  - xRFM training: 0.6-0.8s per round
  - Validation: 5,000 feat/sec (rule-based), 500/sec (GO)
  - LLM ranking: 1-2s per cluster
  - Total: ~5-10 min for 500 features, 3 rounds

  ### SLIDE 12: CODE WORKFLOW

  **Command Line Example:**
  ```bash
  python 4_improved_iterative_refinement.py \
      --data-path data/ccm2_V53I_feat_nonnull.csv \
      --output-dir results/refinement \
      --max-rounds 3 \
      --min-features 50 \
      --corr-threshold 0.9 \
      --agop-threshold 0.001 \
      --no-go

  Output Example:
  Loading data: 12283 samples, 498 columns
  ✓ Correlation matrix ready: (497, 497)

  ROUND 1/3
  Training xRFM on 497 features...
  Filtered: 497 → 350 features (AGOP > 0.001)
  Processing features: 100%|████| 350/350 [02:15]

  ROUND 1 SUMMARY
  Replacements: 45
  Warnings: 12
  Features: 280

  ✓ REFINEMENT COMPLETE
  Final features: 280
  Status: IMPROVED: 62, FIXED: 35, INVALID_WARNING: 8, VALID: 170

  Key Parameters:
  - --max-rounds: Refinement iterations
  - --reduction-rate: Feature retention per round (0.8 = 80%)
  - --corr-threshold: Pearson r for alternatives
  - --agop-threshold: Minimum importance
  - --no-go: Disable GO validation (faster)
  - --verbose: Show xRFM details

  SLIDE 13: BIOLOGICAL RULES DEEP DIVE

  Compartment Rules Table:
  | Compartment   | Allowed                                   | Suspicious         | Forbidden               |
  |---------------|-------------------------------------------|--------------------|-------------------------|
  | Nuclei        | DNA, DAPI, Hoechst, EdU, GFP, RFP         | Actin, Tubulin, ER | Mito, Golgi, Phalloidin |
  | Cytoplasm     | Mito, ER, Golgi, Actin, Tubulin, GFP, RFP | DNA, DAPI, Hoechst | (none)                  |
  | Cells (whole) | (all markers)                             | (none)             | (none)                  |

  Gene Ontology Hierarchy:
  GO:0005623 (cell)
   ├─ GO:0005622 (intracellular)
      ├─ GO:0005634 (nucleus)
      │  └─ GO:0005654 (nucleoplasm)
      └─ GO:0005737 (cytoplasm)
         ├─ GO:0005739 (mitochondrion)
         ├─ GO:0005783 (ER)
         ├─ GO:0005794 (Golgi)
         └─ GO:0005856 (cytoskeleton)

  Validation Comparison:
  - Rule-Based: 100k feat/sec, config-driven, no database
  - GO-Based: 500 feat/sec, hierarchy-aware, auto-updating
  - Combined: GO takes precedence when both available

  Correlation Features:
  - Extracts multiple channels: Cells_Correlation_RWC_AGP_GFP → [AGP, GFP]
  - Validates BOTH channels in compartment
  - Flags suspicious combinations (e.g., DNA_Mito)

  SLIDE 14: LLM PROMPT ENGINEERING

  Prompt Template:
  Rank these 5 correlated CellProfiler features by biological information content.

  Features (Pearson r > 0.9):
  F0: Cells_Intensity_Mean_GFP [AGOP=0.76]
  F1: Cytoplasm_Intensity_Mean_GFP [AGOP=0.74]
  F2: Cytoplasm_Intensity_MeanEdge_GFP [AGOP=0.72]
  F3: Nuclei_Intensity_Mean_GFP [AGOP=0.68]
  F4: Cells_Intensity_Integrated_GFP [AGOP=0.65]

  Ranking Criteria (priority order):
  1. Spatial specificity: Edge/Center > Whole
  2. Measurement precision: Masked > General
  3. Biological interpretability: Clear meaning
  4. Phenotype detection value: Classification utility

  Return ONLY JSON array: ["F0", "F1", "F2", ...]

  LLM Response:
  {"ranked": ["F2", "F1", "F3", "F0", "F4"]}

  Decoded Ranking:
  1. F2: Cytoplasm_Intensity_MeanEdge_GFP (Edge-specific, most precise)
  2. F1: Cytoplasm_Intensity_Mean_GFP (Compartment-specific)
  3. F3: Nuclei_Intensity_Mean_GFP (Nuclear, clear biology)
  4. F0: Cells_Intensity_Mean_GFP (Whole cell, less specific)
  5. F4: Cells_Intensity_Integrated_GFP (Integrated, harder to interpret)

  Design Decisions:
  - Cluster size limited to 10 (performance + context)
  - Safe ID mapping (F0, F1...) to avoid JSON parsing errors
  - Temperature=0 for deterministic ranking
  - Retry with exponential backoff
  - Fallback to AGOP on failure
  - Structured JSON to prevent hallucination

  SLIDE 15: CASE STUDY - INVALID FEATURE FIXED

  Problem:
  - Feature: Nuclei_Intensity_MeanIntensity_Mito
  - AGOP: 0.85 (high importance)
  - Validation: ✗ INVALID
  - Reason: "Mito should NOT be in Nuclei"
  - Context: Mitochondria are cytoplasmic, NOT nuclear

  Analysis Steps:
  1. Find Correlated (r>0.9): 3 alternatives found
    - Cytoplasm_Intensity_MeanIntensity_Mito (r=0.94)
    - Cells_Intensity_MeanIntensity_Mito (r=0.92)
    - Cytoplasm_Intensity_IntegratedIntensity_Mito (r=0.91)
  2. Validate Alternatives: All ✓ VALID
  3. LLM Ranking: ["Cytoplasm_Mean", "Cytoplasm_Integrated", "Cells_Mean"]
  4. Performance Check:
    - Best: Cytoplasm_Intensity_MeanIntensity_Mito
    - AGOP: 0.82
    - Drop: -3% (within SAFE threshold <30%)
    - Decision: SAFE TO REPLACE

  Solution:
  - Before: Nuclei_...Mito (INVALID, AGOP 0.85)
  - After: Cytoplasm_...Mito (VALID, AGOP 0.82)
  - Decision: FIXED
  - Impact: ✓ Performance maintained, ✓ Biologically valid, ✓ More interpretable

  SLIDE 16: CASE STUDY - WARNING SYSTEM

  Problem:
  - Feature: Cytoplasm_Intensity_MeanIntensity_DAPI
  - AGOP: 0.92 (very high importance)
  - Validation: ✗ INVALID
  - Reason: "DAPI should NOT be in Cytoplasm" (DAPI is nuclear stain)

  Analysis:
  1. Alternatives (r>0.9): 3 found
    - Nuclei_Intensity_MeanIntensity_DAPI (r=0.95)
    - Cells_Intensity_MeanIntensity_DAPI (r=0.93)
    - Nuclei_Intensity_IntegratedIntensity_DAPI (r=0.91)
  2. Validation: All ✓ VALID or ⚠ SUSPICIOUS
  3. LLM Ranking: ["Nuclei_Mean", "Nuclei_Integrated", "Cells_Mean"]
  4. Performance Check ⚠ PROBLEM:
    - Best alternative AGOP: 0.41
    - Drop: -55% (SEVERE >50%)
    - Decision: KEEP WITH WARNING

  Warning Issued:
  - Status: INVALID_WARNING
  - Reason: All alternatives drop >50% performance
  - Hypothesis: Nuclear "bleed-through" into cytoplasm, may indicate membrane permeability
  - Explanation Feature: Nuclei_Intensity_Mean_DAPI (r=0.95)
  - Action: Flagged for manual review, documented in warnings

  SLIDE 17: COMPUTATIONAL PERFORMANCE

  Runtime Breakdown (500 features, 3 rounds):
  | Component             | Time  | % Total | Calls |
  |-----------------------|-------|---------|-------|
  | Correlation matrix    | 30.2s | 55.1%   | 1     |
  | xRFM training         | 2.4s  | 4.4%    | 3     |
  | Biological validation | 18.6s | 33.9%   | ~1000 |
  | LLM ranking           | 3.2s  | 5.8%    | ~150  |
  | Other (I/O)           | 0.4s  | 0.8%    | -     |
  | TOTAL                 | 54.8s | 100%    | -     |

  Optimizations:
  - Pre-computed correlation matrix (saves ~3 min/round)
  - GO database caching (30-day cache)
  - Batch LLM calls (max 10 feat/cluster)
  - GPU acceleration (2-3x speedup)
  - Fast-path for uncorrelated features

  Scalability:
  | Features | Samples | Corr Mtx | xRFM | Total   |
  |----------|---------|----------|------|---------|
  | 100      | 10,000  | 2.1s     | 0.3s | ~15s    |
  | 500      | 10,000  | 30.2s    | 0.8s | ~55s    |
  | 1,000    | 10,000  | 118.5s   | 1.2s | ~3.5min |
  | 5,000    | 10,000  | 2,890s   | 4.1s | ~52min  |
  | 10,000   | 10,000  | 11,520s  | 9.8s | ~3.5hr  |

  Complexity:
  - Correlation: O(n² × m) - dominates for large n
  - xRFM: O(m × n × iters) - linear in features
  - Validation: O(n) or O(n × log(GO))
  - Overall: O(n²) dominated by correlation

  Memory:
  - Correlation matrix: ~8MB per 1,000 features
  - Peak: ~200MB for typical workflow

  SLIDE 18: COMPARISON WITH OTHER METHODS

  Method Comparison Table:
  | Feature               | Our Pipeline | Manual Selection | PyCytoMiner | AutoML (TPOT) |
  |-----------------------|--------------|------------------|-------------|---------------|
  | Biological Validation | ✓✓✓ Auto     | ✓✓ Manual        | ✗ None      | ✗ None        |
  | Feature Importance    | ✓✓✓ AGOP     | ✗ None           | ✓✓ Variance | ✓✓ Model-dep  |
  | Interpretability      | ✓✓✓ LLM      | ✓✓✓ Expert       | ✗ Stats     | ✗ Black-box   |
  | Performance           | ✓✓✓ 0.992    | ✓✓ ~0.980        | ✓ 0.975     | ✓✓✓ 0.988     |
  | Automation            | ✓✓✓ Full     | ✗ Manual         | ✓✓✓ Full    | ✓✓✓ Full      |
  | Warning System        | ✓✓✓ Auto     | ✗ None           | ✗ None      | ✗ None        |
  | Runtime (500 feat)    | ~1 min       | Hours            | ~10s        | ~30 min       |
  | Scalability (>5k)     | ✓✓ O(n²)     | ✗ Impract.       | ✓✓✓ O(n)    | ✓✓ O(n·m)     |
  | Domain Knowledge      | ✓✓✓ GO+Rules | ✓✓✓ Expert       | ✗ None      | ✗ None        |

  Key Advantages:
  - ✓ Biological validation built-in (GO hierarchy, 48k terms)
  - ✓ Interpretability prioritized (LLM ranks by spatial specificity)
  - ✓ Performance maintained (AGOP ensures retention of important features)
  - ✓ Systematic warning system (flags edge cases with explanation)
  - ✓ Reproducible + automated (config-driven, no manual inspection)

  SLIDE 19: LIMITATIONS & FUTURE WORK

  Current Limitations:
  1. Scalability: O(n²) correlation, ~800MB for 10k feat, ~3.5hr runtime
  2. Biological Rules Coverage: Limited to common markers, GO lags new markers
  3. LLM Dependency: API costs (~$0.50/1k feat), rate limits (50 req/min), requires internet
  4. Single-cell Focus: Designed for cell-level, population features ignored
  5. Correlation Threshold: r=0.9 may be too strict, misses non-linear relationships

  Future Work:
  1. Scalability: Incremental correlation (LSH), distributed computation, sparse matrices
  2. Rule Database: Crowdsource rules, dynamic GO updates, context-aware validation
  3. LLM: Local model fallback, cache common rankings, pre-trained ranking model
  4. Multi-level: Extend to well/plate level, hierarchical validation, batch-aware refinement
  5. Adaptive Thresholds: Data-driven threshold, non-linear correlation, phenotype-specific tuning

  Known Edge Cases:
  - Mitochondrial DNA in cytoplasm → Add Mt-DNA exception rules
  - Nuclear envelope continuous with ER → Proximity-based validation
  - Novel markers not in GO → Similarity-based inference
  - Transfection artifacts → QC pre-filtering
  - Rare cell states (apoptosis, mitosis) → Cell cycle stage rules

  Ongoing Research:
  1. Multi-modal integration (morphology + RNA-seq + proteomics)
  2. Active learning (user feedback improves LLM)
  3. Causal feature discovery (beyond correlation)
  4. Real-time validation (CellProfiler integration)
  5. Cross-lab generalization (transfer learning)

  SLIDE 20: CONCLUSIONS & KEY TAKEAWAYS

  Main Achievement:
  "We built an automated pipeline for biologically validated, interpretable feature selection in high-dimensional CellProfiler data"

  Core Innovations:
  1. Biological Validation Engine: Rule-based + GO hierarchy, catches 15-20% invalid features, automatic and reproducible
  2. xRFM Feature Learning: Gradient-based AGOP, adaptive regularization, GPU-accelerated
  3. LLM-Guided Refinement: Claude 3.7 ranks by interpretability, performance-aware (60/40 balance), warning system for edge cases

  Impact Metrics:
  - 43.7% Fewer Features (497 → 280)
  - +0.23% AUROC (0.990 → 0.992)
  - 97.1% Valid Features (vs ~80% baseline)
  - <1 Minute Runtime (500 features, 3 rounds)

  Practical Benefits:
  - Faster inference (fewer features to compute)
  - Better interpretability (domain experts can explain)
  - Fewer artifacts (invalid features removed)
  - Systematic validation (no manual inspection)
  - Audit trail (every decision logged)
  - Reproducible (config-driven, version controlled)

  Use Cases:
  - Drug screening: Identify phenotype-relevant features
  - Disease modeling: Select interpretable biomarkers
  - Quality control: Validate feature biology before analysis
  - Multi-lab studies: Ensure consistent feature usage
  - Exploratory analysis: Reduce dimensionality intelligently

  Availability:
  - Code: github.com/[your-lab]/llm-guided-cp-feat-select
  - Docs: IMPROVED_REFINEMENT_GUIDE.md
  - Data: Example datasets + compartment rules provided
  - Support: Open for collaboration

  Contact:
  - [Your Email]
  - [Lab Website]
  - [GitHub]

  ---
  STYLE SPECIFICATIONS FOR GEMINI

  Theme: Cyberpunk/coding aesthetic with scientific rigor

  Color Palette:
  - Background: Dark (#0a0e27, #1a1f3a)
  - Primary accent: Cyan (#00f0ff)
  - Secondary accent: Purple (#b24bf3)
  - Success/Valid: Green (#00ff41)
  - Warning: Yellow/Orange (#ffaa00)
  - Error/Invalid: Red (#ff0055)

  Typography:
  - Code/Data/Metrics: Monospace (Fira Code, JetBrains Mono, Courier New)
  - Body text: Clean sans-serif (Inter, Space Grotesk, Arial)
  - Headers: Bold monospace or stylized sans-serif

  Visual Elements:
  - Terminal-style text boxes with prompt symbols (>)
  - Box-drawing characters for tables (┌─┐│└┘├┤)
  - ASCII art for diagrams and flowcharts
  - Minimal icons (✓ ✗ ⚠ ➜ checkmarks, warnings, arrows)
  - No stock photos or decorative images
  - Data visualizations: Bar charts, line graphs, heatmaps (all in neon colors)

  Layout Principles:
  - Dark backgrounds throughout
  - High contrast for readability
  - Generous whitespace
  - Consistent alignment
  - Code blocks with syntax highlighting
  - Tables with clear borders
  - Hierarchical information (trees, indentation)

  Animations:
  - Simple fade-in only
  - No flashy transitions
  - Subtle scan-line effects on backgrounds optional

  Page Numbers:
  - Bottom right corner: [01/20] through [20/20]
  - Monospace font

  Section Headers:
  - Use "━" characters for horizontal dividers
  - Neon glow effect (subtle)
  - All caps for major sections

  Example Terminal Style:
  ┌─ terminal ──────────────────────────┐
  │ $ command --options                 │
  │ ✓ Output successful                 │
  │ Processing: 100%|████████| 350/350  │
  └─────────────────────────────────────┘

  Inspiration References:
  - GitHub Dark theme
  - VS Code Dark+ theme
  - Vercel dashboard
  - Matrix-style data visualization
  - Cyberpunk 2077 UI (simplified)
  - Terminal/CLI interfaces

  ---
  Generate all 20 slides maintaining this aesthetic and including all the data provided above. Prioritize clarity and scientific accuracy while keeping the cyberpunk
  visual style.

  This comprehensive prompt includes all the content from the 20 slides organized for Gemini to parse and generate the complete presentation. You can paste this directly
   into Gemini with your existing template.
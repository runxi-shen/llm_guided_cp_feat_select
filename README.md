# LLM-Guided CellProfiler Feature Selection

**Phase 1 Complete ✓** - Biological validation system operational

Biologically-informed feature selection for CellProfiler image-based profiling that combines biological knowledge, LLM reasoning, and predictive importance.

---

## The Problem

Current feature selection for image-based profiling (e.g., Pycytominer's `correlation_threshold`) removes highly correlated features based purely on statistics. This approach:

- **Ignores biological plausibility**: Can keep nonsensical features like `Nuclei_Correlation_K_GFP_Mito` (measuring mitochondria in nucleus - impossible!)
- **Lacks interpretability**: No explanation for *why* features were selected or removed
- **May discard meaningful features**: Biologically important but correlated features removed arbitrarily

## Our Approach

We propose a **three-layer validation system**:

1. **✓ Biological Rules Engine** (Phase 1 - COMPLETE): Validate compartment-channel compatibility using Gene Ontology annotations
2. **LLM-Powered Validation** (Phase 2 - Planned): Multi-model consensus with Claude API for context-aware reasoning
3. **AGOP Predictive Importance** (Phase 3 - Planned): Rank features by their actual contribution to predictions (inspired by xRFM)

**Goal**: Select features that are BOTH biologically interpretable AND predictively valuable.

---

## Quick Start

### Installation

```bash
# Clone and navigate to project
cd llm_guided_cp_feat_select

# Install dependencies with Pixi (all dependencies already configured)
pixi install
```

### Validate Your Features in 3 Steps

**1. Extract sample from your CellProfiler data:**
```bash
pixi run python scripts/llm_guided/extract_sample.py \
  --input data/interim/large_files/your_cellprofiler_file.csv \
  --output data/interim
```

**2. Run biological validation:**
```bash
pixi run python scripts/llm_guided/validate_features.py \
  --input data/interim/sample_features.csv \
  --output data/processed/validation_report.csv \
  --html-report
```

**3. View results:**
```bash
# Open HTML report
open data/processed/validation_report.html

# Or check CSV
head data/processed/validation_report.csv
```

---

## Project Status

### ✓ Phase 1 Complete (Biological Rules Engine)

**Implemented:**
- ✅ Feature name parser with CellProfiler format support
- ✅ Gene Ontology integration (48,170 GO terms)
- ✅ Rule-based + GO hierarchical validation
- ✅ CLI tool with HTML report generation
- ✅ Comprehensive documentation

**Results on Real Data (CCM2 V53I, 578 features):**
- **98.3% VALID** (568 features)
- **1.7% INVALID** (10 features) - All biologically impossible
- Invalid examples: Mitochondria in nucleus, DNA correlations in cytoplasm

### Planned

- **Phase 2**: LLM validation with Claude API for complex biological reasoning
- **Phase 3**: AGOP importance ranking for predictive value
- Integration with Pycytominer
- Benchmarking on public datasets

---

## Key Features

### 1. Feature Parser

Structured parsing of CellProfiler feature names:

```python
from feature_parser import parse_feature_name

feature = parse_feature_name("Nuclei_Intensity_MeanIntensity_DNA")
print(feature.compartment)  # "Nuclei"
print(feature.channel)      # "DNA"
print(feature.category)     # "Intensity"
```

### 2. Gene Ontology Validation

Uses GO hierarchies for biological validation:

```python
from go_fetcher import validate_channel_compartment, get_go_ontology

ontology = get_go_ontology()
result = validate_channel_compartment("Mito", "Cytoplasm", ontology)
# {'valid': True, 'reason': 'Mito (mitochondrion) is validly localized in Cytoplasm'}
```

### 3. Biological Validator

Combines rules + GO for comprehensive validation:

```python
from biological_rules import BiologicalValidator

validator = BiologicalValidator("data/processed/llm_configs/compartment_rules.yaml")
result = validator.validate_feature(parsed_feature)
# ValidationResult(status=INVALID, reason="Mito should NOT be in Nuclei")
```

### 4. CLI Tool

```bash
# Full validation with HTML report
pixi run python scripts/llm_guided/validate_features.py \
  --input data/sample.csv \
  --output results/validation.csv \
  --html-report

# Filter to keep only valid features
pixi run python scripts/llm_guided/validate_features.py \
  --input data/sample.csv \
  --output results/valid_only.csv \
  --filter-invalid
```

---

## Validation Examples

| Feature | Status | Reason |
|---------|--------|--------|
| `Nuclei_Intensity_MeanIntensity_DNA` | ✓ VALID | DNA is nuclear |
| `Nuclei_Intensity_MeanIntensity_Mito` | ✗ INVALID | Mito not in nucleus |
| `Cytoplasm_Intensity_MeanIntensity_Mito` | ✓ VALID | Mito is cytoplasmic |
| `Nuclei_Intensity_MeanIntensity_Actin` | ⚠ SUSPICIOUS | Nuclear actin rare |
| `Cells_Correlation_DNA_Mito` | ⚠ SUSPICIOUS | Unusual correlation |
| `Nuclei_AreaShape_Area` | ✓ VALID | Morphological (no channel) |

---

## Project Structure

```
llm_guided_cp_feat_select/
├── data/
│   ├── raw/
│   │   └── go_rules/               # Gene Ontology cache
│   │       └── go-basic.obo
│   ├── interim/                    # Sample data
│   │   ├── feature_names.txt
│   │   ├── sample_features.csv
│   │   └── large_files/
│   └── processed/
│       ├── llm_configs/            # Validation rules
│       │   └── compartment_rules.yaml
│       ├── validation_report.csv
│       └── validation_report.html
│
├── scripts/
│   └── llm_guided/
│       ├── extract_sample.py       # Data extraction
│       ├── feature_parser.py       # Feature parsing
│       ├── go_fetcher.py          # GO integration
│       ├── biological_rules.py     # Validation logic
│       └── validate_features.py    # CLI tool
│
├── docs/
│   ├── biological_rules_guide.md  # How validation works
│   └── adding_custom_rules.md     # Customization guide
│
├── notebooks/                      # Analysis notebooks
└── pyproject.toml                 # Pixi dependencies
```

---

## Documentation

- **[Biological Rules Guide](docs/biological_rules_guide.md)** - How validation works, validation categories, GO integration
- **[Customization Guide](docs/adding_custom_rules.md)** - Add new markers, compartments, cell-type specific rules

### Quick API Reference

**Parse features:**
```python
from feature_parser import parse_feature_name, analyze_features

# Parse single feature
feature = parse_feature_name("Nuclei_Intensity_MeanIntensity_DNA")

# Analyze feature set
features = ["Nuclei_AreaShape_Area", "Cytoplasm_Intensity_Mean_Mito"]
stats = analyze_features(features)
```

**Validate features:**
```python
from biological_rules import BiologicalValidator, validate_feature_set

# Single feature validation
validator = BiologicalValidator("compartment_rules.yaml")
result = validator.validate_feature(parsed_feature)

# Batch validation
results_df = validate_feature_set(feature_list, validator)
```

**GO integration:**
```python
from go_fetcher import get_go_ontology, get_cellular_component_terms

ontology = get_go_ontology()
cc_terms = get_cellular_component_terms(ontology)
```

---

## CLI Usage

### Basic Validation

```bash
pixi run python scripts/llm_guided/validate_features.py \
  --input data/interim/sample_features.csv \
  --output results/validation.csv
```

### Advanced Options

```bash
# Without Gene Ontology (faster, rule-based only)
--no-go

# Filter to keep only valid features
--filter-invalid

# Generate HTML report
--html-report

# Custom config
--config path/to/custom_rules.yaml
```

### Example Workflow

```bash
# 1. Extract sample
pixi run python scripts/llm_guided/extract_sample.py \
  --input data/interim/large_files/ccm2_V53I.csv \
  --output data/interim \
  --nrows 1000 \
  --sample-size 100

# 2. Validate with HTML report
pixi run python scripts/llm_guided/validate_features.py \
  --input data/interim/sample_features.csv \
  --output data/processed/validation_report.csv \
  --html-report

# 3. Create filtered dataset with valid features only
pixi run python scripts/llm_guided/validate_features.py \
  --input data/interim/sample_features.csv \
  --output data/processed/valid_features_only.csv \
  --filter-invalid
```

---

## Customization

### Adding New Channel Markers

**1. Update rules** (`data/processed/llm_configs/compartment_rules.yaml`):
```yaml
Nuclei:
  allowed:
    - DNA
    - MyNewMarker  # Add here
```

**2. Add GO mapping** (`scripts/llm_guided/go_fetcher.py`):
```python
def channel_to_go_mapping():
    return {
        ...
        "MyNewMarker": "GO:XXXXXXX",
    }
```

See [Customization Guide](docs/adding_custom_rules.md) for details.

---

## Testing

```bash
# Test feature parser
pixi run python scripts/llm_guided/feature_parser.py

# Test GO integration
pixi run python scripts/llm_guided/go_fetcher.py

# Test biological validation
pixi run python scripts/llm_guided/biological_rules.py
```

---

## Dependencies

Managed via Pixi (see `pyproject.toml`):

**Core:**
- pandas, polars - Data manipulation
- pronto - Gene Ontology parsing
- pyyaml - Configuration files

**Analysis:**
- matplotlib, seaborn - Visualization
- scikit-learn, scipy - Machine learning
- xgboost, cupy-cuda12x - Advanced ML

**Future (Phase 2):**
- anthropic - Claude API integration

---

## Future Work

### Phase 2: LLM-Powered Validation
- Claude API for complex biological reasoning
- Multi-turn conversation for ambiguous cases
- Literature-based fact-checking
- Cell-type and context-aware validation

### Phase 3: AGOP Predictive Importance
- Feature ranking by predictive contribution
- Integration with xRFM-style methods
- Performance-based feature selection

---

## References

- **Gene Ontology**: http://geneontology.org/
- **CellProfiler**: https://cellprofiler.org/
- **Pronto**: https://github.com/althonos/pronto

---

## License

MIT License

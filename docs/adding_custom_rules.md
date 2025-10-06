# Adding Custom Rules and Channels

This guide explains how to customize the biological validation system for your specific experiments.

## Adding a New Channel Marker

### Step 1: Add to Compartment Rules

Edit `data/processed/llm_configs/compartment_rules.yaml`:

```yaml
compartment_channel_rules:
  Nuclei:
    allowed:
      - DNA
      - DAPI
      - MyNewMarker  # Add your marker here
    suspicious: []
    forbidden: []

  Cytoplasm:
    allowed:
      - Mito
      - ER
      - MyNewMarker  # Add if valid in cytoplasm too
```

**Decision criteria:**
- **allowed**: Expected and common in this compartment
- **suspicious**: Rare but biologically possible
- **forbidden**: Biologically impossible

### Step 2: Add GO Term Mapping (Optional but Recommended)

Edit `scripts/llm_guided/go_fetcher.py`:

```python
def channel_to_go_mapping() -> Dict[str, str]:
    """Map channel markers to GO IDs."""
    mapping = {
        # Existing markers
        "DNA": "GO:0005634",
        "Mito": "GO:0005739",

        # Add your new marker
        "MyNewMarker": "GO:XXXXXXX",  # Find GO ID from geneontology.org
    }
    return mapping
```

**Finding GO IDs:**
1. Go to http://geneontology.org/
2. Search for your marker's localization (e.g., "lysosome")
3. Copy the GO ID (e.g., "GO:0005764")

### Step 3: Test the New Marker

```bash
# Create test features
echo "Nuclei_Intensity_MeanIntensity_MyNewMarker
Cytoplasm_Intensity_MeanIntensity_MyNewMarker" > test_features.txt

# Validate
pixi run python scripts/llm_guided/validate_features.py \
  --input test_features.txt \
  --output test_results.csv
```

---

## Adding a New Compartment

CellProfiler supports custom compartments (e.g., "Vesicles", "Organelles"). Here's how to add them:

### Step 1: Add Compartment Rules

Edit `data/processed/llm_configs/compartment_rules.yaml`:

```yaml
compartment_channel_rules:
  # Existing compartments
  Nuclei: {...}
  Cytoplasm: {...}
  Cells: {...}

  # New compartment
  Vesicles:
    allowed:
      - VesicleMarker
      - GFP
    suspicious:
      - DNA
    forbidden:
      - Actin
```

### Step 2: Add GO Mapping

Edit `scripts/llm_guided/go_fetcher.py`:

```python
def get_compartment_to_go_mapping() -> Dict[str, str]:
    """Map CellProfiler compartments to GO IDs."""
    return {
        "Nuclei": "GO:0005634",
        "Cytoplasm": "GO:0005737",
        "Cells": "GO:0005623",
        "Vesicles": "GO:0031982",  # Add GO term for vesicle
    }
```

### Step 3: Update Validation Logic (if needed)

If your compartment has special validation rules, edit `scripts/llm_guided/go_fetcher.py`:

```python
def is_valid_localization(channel_go_id, compartment, ontology):
    """Validate channel-compartment compatibility."""

    # ... existing code ...

    # Add custom logic for Vesicles
    if compartment == "Vesicles":
        # Vesicles are part of endomembrane system
        endomembrane = ontology.get("GO:0012505")
        if endomembrane and endomembrane in channel_term.superclasses():
            return True

    # ... existing code ...
```

---

## Modifying Validation Strictness

### Make Validation More Permissive

**Move markers from forbidden → suspicious:**

```yaml
Nuclei:
  suspicious:
    - Actin
    - ER  # Moved from forbidden (nuclear envelope is ER)
  forbidden:
    - Mito
    # Removed ER from here
```

**Move markers from suspicious → allowed:**

```yaml
Nuclei:
  allowed:
    - DNA
    - Actin  # Moved from suspicious (accept nuclear actin)
  suspicious:
    # Removed Actin from here
```

### Make Validation More Strict

**Move markers from allowed → suspicious:**

```yaml
Cytoplasm:
  allowed:
    - Mito
    - ER
  suspicious:
    - DNA  # Moved from allowed (be more careful about cytoplasmic DNA)
```

**Move markers from suspicious → forbidden:**

```yaml
Nuclei:
  suspicious: []
  forbidden:
    - Mito
    - ER  # Moved from suspicious (treat as invalid)
```

---

## Cell-Type Specific Rules

Different cell types may have different localization patterns. Create custom configs:

### Option 1: Separate Config Files

```bash
# Create cell-type specific configs
data/processed/llm_configs/
├── compartment_rules.yaml        # Default
├── compartment_rules_neurons.yaml
└── compartment_rules_fibroblasts.yaml
```

**Usage:**
```bash
pixi run python scripts/llm_guided/validate_features.py \
  --config data/processed/llm_configs/compartment_rules_neurons.yaml \
  --input data/neuron_features.csv \
  --output results/neuron_validation.csv
```

### Option 2: Context-Dependent Rules (Advanced)

Edit `biological_rules.py` to support context:

```python
class BiologicalValidator:
    def __init__(self, config_path, cell_type=None):
        self.cell_type = cell_type

        # Load rules
        with open(config_path) as f:
            config = yaml.safe_load(f)

        # Override with cell-type specific rules
        if cell_type and f"{cell_type}_overrides" in config:
            overrides = config[f"{cell_type}_overrides"]
            # Merge overrides...
```

---

## Handling Experimental Perturbations

Some experiments alter normal localization (e.g., drug treatments, mutations).

### Strategy 1: Create Experiment-Specific Rules

```yaml
# compartment_rules_drug_treated.yaml
compartment_channel_rules:
  Nuclei:
    allowed:
      - DNA
      - Mito  # Drug causes mitochondrial import to nucleus (abnormal but real)
    suspicious:
      - ER
    forbidden: []
```

### Strategy 2: Disable Specific Validations

Create a minimal config that only checks critical rules:

```yaml
# compartment_rules_minimal.yaml
compartment_channel_rules:
  Nuclei:
    allowed: []  # Empty = allow everything
    suspicious: []
    forbidden:
      - Golgi  # Only forbid obviously impossible cases

  Cytoplasm:
    allowed: []
    forbidden: []

  Cells:
    allowed: []
    forbidden: []
```

---

## Adding Correlation Rules

### Expected Correlations

Correlations you expect to see (won't be flagged as suspicious):

```yaml
correlation_rules:
  expected_correlations:
    - [DNA, Histone]     # DNA and histones colocalize
    - [ER, Golgi]        # Endomembrane system
    - [Actin, Myosin]    # Cytoskeleton components
    - [MyProteinA, MyProteinB]  # Your custom interaction
```

### Suspicious Correlations

Correlations that are unusual (even if both channels are valid):

```yaml
correlation_rules:
  suspicious_correlations:
    - [DNA, Mito]        # Nuclear vs cytoplasmic
    - [Golgi, DNA]
    - [MyMarkerX, MyMarkerY]  # Your unusual pair
```

### Disable Correlation Validation

```yaml
correlation_rules:
  require_both_channels_valid: false  # Don't validate correlations
```

---

## Advanced: Custom Validation Logic

For complex validation logic, extend the `BiologicalValidator` class:

### Example: Add Time-Dependent Validation

```python
# In biological_rules.py

class TimeAwareBiologicalValidator(BiologicalValidator):
    def __init__(self, config_path, timepoint=None):
        super().__init__(config_path)
        self.timepoint = timepoint

    def _check_rule_based(self, feature):
        status = super()._check_rule_based(feature)

        # Override rules based on timepoint
        if self.timepoint == "early":
            # Early timepoints: mitochondria can be anywhere (during division)
            if feature.channel == "Mito":
                return ValidationStatus.VALID

        return status
```

**Usage:**
```python
validator = TimeAwareBiologicalValidator(
    config_path="compartment_rules.yaml",
    timepoint="early"
)
```

---

## Testing Your Custom Rules

### 1. Unit Test Specific Features

```python
from biological_rules import BiologicalValidator
from feature_parser import parse_feature_name

validator = BiologicalValidator("my_custom_rules.yaml")

# Test your markers
test_cases = [
    ("Nuclei_Intensity_Mean_MyMarker", "VALID"),
    ("Cytoplasm_Intensity_Mean_MyMarker", "VALID"),
    ("Nuclei_Intensity_Mean_WrongMarker", "INVALID"),
]

for feature_name, expected_status in test_cases:
    feature = parse_feature_name(feature_name)
    result = validator.validate_feature(feature)
    assert result.status.value == expected_status, f"Failed: {feature_name}"
    print(f"✓ {feature_name}: {result.status.value}")
```

### 2. Validate Test Dataset

```bash
# Create test features
cat > test_features.csv << EOF
feature_name
MyCompartment_Intensity_Mean_MyMarker
MyCompartment_AreaShape_Area
EOF

# Validate
pixi run python scripts/llm_guided/validate_features.py \
  --config my_custom_rules.yaml \
  --input test_features.csv \
  --output test_results.csv
```

### 3. Check GO Mapping

```python
from go_fetcher import get_go_ontology, channel_to_go_mapping

# Load ontology
ontology = get_go_ontology()

# Check your mappings
mapping = channel_to_go_mapping()
for channel, go_id in mapping.items():
    if go_id:
        term = ontology[go_id]
        print(f"{channel} → {go_id} ({term.name})")
```

---

## Troubleshooting

### Issue: My marker is treated as invalid everywhere

**Cause:** Not in any `allowed` lists and GO mapping missing.

**Fix:**
1. Add to `allowed` lists in YAML
2. Add GO mapping in `go_fetcher.py`

### Issue: GO validation doesn't work for my marker

**Cause:** Incorrect GO ID or GO hierarchy doesn't match expectations.

**Fix:**
1. Verify GO ID at http://geneontology.org/
2. Check GO term parents/hierarchy
3. Consider using rule-based validation instead

### Issue: Validation is too strict for my experiment

**Cause:** Default rules assume normal cellular localization.

**Fix:**
1. Create experiment-specific config file
2. Move markers from `forbidden` → `suspicious` or `allowed`
3. Or use `--no-go` flag for rule-based only

---

## Best Practices

1. **Document your changes**: Add comments to YAML explaining why you modified rules
2. **Version control your configs**: Keep custom configs in git
3. **Test incrementally**: Test each change before validating full dataset
4. **Start permissive**: Begin with generous rules, then tighten as needed
5. **Consult experts**: For unusual localizations, consult cell biologists
6. **Keep GO updated**: Redownload GO database periodically (`--force-download`)

---

## Examples

### Example 1: Adding Lysosome Marker

```yaml
# compartment_rules.yaml
compartment_channel_rules:
  Cytoplasm:
    allowed:
      - Mito
      - LAMP1  # Lysosomal marker
```

```python
# go_fetcher.py
def channel_to_go_mapping():
    return {
        ...
        "LAMP1": "GO:0005764",  # lysosome
    }
```

### Example 2: Neuronal Cells with Nuclear Actin

```yaml
# compartment_rules_neurons.yaml
compartment_channel_rules:
  Nuclei:
    allowed:
      - DNA
      - Actin  # Nuclear actin common in neurons
```

### Example 3: Drug Treatment Study

```yaml
# compartment_rules_drug.yaml
compartment_channel_rules:
  Nuclei:
    allowed:
      - DNA
    suspicious:
      - Mito  # Drug may cause mitochondrial accumulation
      - ER
    forbidden:
      - Golgi  # Still impossible

correlation_rules:
  suspicious_correlations:
    - [DNA, Mito]  # Check for this unusual pattern
```

---

## Getting Help

If you need help customizing rules:

1. Check the biological literature for your marker
2. Search Gene Ontology: http://geneontology.org/
3. Consult the CellProfiler forum: https://forum.image.sc/tag/cellprofiler
4. Review this project's GitHub issues

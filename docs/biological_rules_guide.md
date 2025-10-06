# Biological Rules Validation Guide

## Overview

The biological rules validation system checks whether CellProfiler features make biological sense based on **compartment-channel compatibility**. For example, it flags features like "measuring mitochondria in the nucleus" as biologically invalid since mitochondria are cytoplasmic organelles.

## How Validation Works

The system uses a **two-layer approach**:

### 1. Rule-Based Validation (YAML Config)

Fast, deterministic validation using predefined rules in `compartment_rules.yaml`:

```yaml
compartment_channel_rules:
  Nuclei:
    allowed: [DNA, DAPI, Hoechst]
    suspicious: [Actin]  # Rare but possible (nuclear actin)
    forbidden: [Mito, Golgi, ER]
```

**Logic:**
- **Allowed**: Biologically expected → `VALID`
- **Suspicious**: Unusual but possible → `SUSPICIOUS`
- **Forbidden**: Biologically impossible → `INVALID`

### 2. Gene Ontology (GO) Hierarchical Validation

Uses GO term hierarchies to validate localization:

```python
# Example: Is mitochondrion valid in cytoplasm?
channel_go = "GO:0005739"  # mitochondrion
compartment_go = "GO:0005737"  # cytoplasm

# Check if mitochondrion is_a cytoplasmic_part (YES)
# Result: VALID
```

**Advantages:**
- Leverages curated biological knowledge
- Handles complex hierarchies (e.g., ER is part of endomembrane system)
- Auto-updates with GO database

**GO takes precedence** when both methods are enabled.

---

## Validation Categories

### Valid Features

Features that are biologically sensible:

| Feature | Why Valid |
|---------|-----------|
| `Nuclei_Intensity_MeanIntensity_DNA` | DNA is nuclear |
| `Cytoplasm_Intensity_MeanIntensity_Mito` | Mitochondria are cytoplasmic |
| `Cells_Correlation_DNA_ER` | Whole cell contains both |
| `Nuclei_AreaShape_Area` | Morphological (no channel) |

### Suspicious Features

Unusual but biologically possible - may need expert review:

| Feature | Why Suspicious |
|---------|---------------|
| `Nuclei_Intensity_MeanIntensity_Actin` | Nuclear actin exists but is rare |
| `Cytoplasm_Intensity_MeanIntensity_DNA` | Mitochondrial DNA possible |
| `Cells_Correlation_DNA_Mito` | Unusual colocalization |

**Recommendation:** Review suspicious features case-by-case based on your experimental context.

### Invalid Features

Biologically impossible or highly implausible - should be filtered:

| Feature | Why Invalid |
|---------|------------|
| `Nuclei_Intensity_MeanIntensity_Mito` | Mitochondria are NOT nuclear |
| `Nuclei_Correlation_Mito_GFP` | Mitochondria can't be in nucleus |
| `Cytoplasm_Intensity_StdDev_DAPI` | DAPI is a nuclear stain |

**Recommendation:** Remove these features from analysis.

---

## Special Cases

### 1. Correlation Features

Correlation features measure colocalization between **two channels**:

```
Cells_Correlation_Correlation_DNA_ER
                    ^^^^^^^^^^^^^ ^^^
                    measurement   channels: DNA, ER
```

**Validation Logic:**
- Both channels must be valid in the compartment
- Some correlations are flagged as suspicious even if both channels are valid

**Examples:**

```python
# VALID - Both DNA and ER can be in whole cell
"Cells_Correlation_DNA_ER" → VALID

# INVALID - Mito cannot be in nucleus
"Nuclei_Correlation_DNA_Mito" → INVALID

# SUSPICIOUS - Unusual colocalization
"Cells_Correlation_DNA_Mito" → SUSPICIOUS
```

### 2. Morphological Features

Morphological features don't measure intensity, so they don't have channel restrictions:

```python
"Nuclei_AreaShape_Area" → VALID (no channel)
"Cytoplasm_Location_Center_X" → VALID (no channel)
"Cells_Neighbors_NumberOfNeighbors" → VALID (no channel)
```

**Categories:** `AreaShape`, `Location`, `Neighbors`

### 3. Generic Markers (GFP, RFP, etc.)

Generic fluorescent proteins can be expressed anywhere:

```python
"Nuclei_Intensity_Mean_GFP" → VALID (GFP can be nuclear)
"Cytoplasm_Intensity_Mean_GFP" → VALID (GFP can be cytoplasmic)
```

**Generic markers:** GFP, RFP, CFP, YFP, mCherry, etc.

### 4. Whole Cell Compartment

"Cells" compartment represents the entire cell, so almost everything is valid:

```python
"Cells_Intensity_Mean_DNA" → VALID (cells contain nuclei)
"Cells_Intensity_Mean_Mito" → VALID (cells contain mitochondria)
"Cells_Correlation_DNA_Mito" → SUSPICIOUS (unusual correlation)
```

---

## Gene Ontology Integration

### How GO Terms Work

Gene Ontology organizes biological knowledge in hierarchies:

```
GO:0005623 (cell)
├─ GO:0005622 (intracellular)
   ├─ GO:0005634 (nucleus)
   ├─ GO:0005737 (cytoplasm)
      ├─ GO:0005739 (mitochondrion)
      ├─ GO:0005783 (endoplasmic reticulum)
      └─ GO:0005794 (Golgi apparatus)
```

**Key Relationship:** `is_a` (inheritance)

Example: "mitochondrion `is_a` cytoplasmic part"

### Channel → GO Mapping

Common markers are mapped to GO terms:

| Channel | GO ID | GO Term |
|---------|-------|---------|
| DNA | GO:0005634 | nucleus |
| Mito | GO:0005739 | mitochondrion |
| ER | GO:0005783 | endoplasmic reticulum |
| Golgi | GO:0005794 | Golgi apparatus |
| Actin | GO:0005856 | cytoskeleton |

### Validation Algorithm

```python
def is_valid_localization(channel_go, compartment_go, ontology):
    """Check if channel can be in compartment using GO hierarchy."""

    # Special case: Whole cell contains everything
    if compartment == "Cells":
        return True

    # Get GO terms
    channel_term = ontology[channel_go]
    compartment_term = ontology[compartment_go]

    # Check if channel is a descendant of compartment
    if compartment_term in channel_term.superclasses():
        return True  # VALID

    # Nuclei: Only nuclear components
    if compartment == "Nuclei":
        nucleoplasm = ontology["GO:0005654"]
        return nucleoplasm in channel_term.superclasses()

    # Cytoplasm: Cytoplasmic + organelles (but not nuclear)
    if compartment == "Cytoplasm":
        # Check cytoplasmic
        if cytoplasmic_part in channel_term.superclasses():
            return True
        # Check if it's an organelle (but not nuclear)
        if organelle in channel_term.superclasses():
            if nucleus not in channel_term.superclasses():
                return True

    return False  # INVALID
```

---

## Configuration

### Compartment Rules YAML

Location: `data/processed/llm_configs/compartment_rules.yaml`

```yaml
compartment_channel_rules:
  Nuclei:
    allowed:
      - DNA
      - DAPI
      - Hoechst
      - EdU
      - GFP
      - RFP
    suspicious:
      - Actin      # Nuclear actin exists but rare
      - Tubulin    # Nuclear microtubules rare
      - ER         # Nuclear envelope continuous with ER
    forbidden:
      - Mito
      - MitoTracker
      - Golgi
      - GM130
      - Phalloidin

  Cytoplasm:
    allowed:
      - Mito
      - ER
      - Golgi
      - Actin
      - Tubulin
      - GFP
    suspicious:
      - DNA        # Mitochondrial DNA possible
      - DAPI       # Can bleed from nucleus
    forbidden: []

  Cells:
    # Whole cell - everything allowed
    allowed: [...]
    forbidden: []

# Correlation-specific rules
correlation_rules:
  require_both_channels_valid: true
  suspicious_correlations:
    - [DNA, Mito]    # Nuclear vs cytoplasmic
    - [Golgi, DNA]   # Cytoplasmic vs nuclear
```

### Modifying Rules

**1. Add a new channel:**

```yaml
Nuclei:
  allowed:
    - DNA
    - MyNewMarker  # Add here
```

**2. Change classification:**

```yaml
Nuclei:
  allowed:
    - Actin  # Move from suspicious to allowed
  suspicious:
    # Remove Actin from here
```

**3. Add GO mapping** (in `go_fetcher.py`):

```python
def channel_to_go_mapping():
    return {
        ...
        "MyNewMarker": "GO:XXXXXXX",
    }
```

---

## Performance Considerations

### GO Validation Performance

- **Initial load**: ~2 seconds (loads 48,170 GO terms)
- **Validation speed**: ~5,000 features/second
- **Caching**: GO database cached for 30 days

### Rule-Based Only Mode

For faster validation without GO:

```bash
pixi run python scripts/llm_guided/validate_features.py \
  --input data/sample.csv \
  --output results/validation.csv \
  --no-go  # Disable GO validation
```

**Speed:** ~100,000 features/second

---

## Common Edge Cases

### 1. Multi-channel Correlations

```python
# Two channels in feature name
"Cells_Correlation_RWC_AGP_GFP"
# Channels: AGP, GFP (both extracted from name)
```

**Validation:** Both AGP and GFP must be valid in Cells compartment.

### 2. Nuclear Envelope

The nuclear envelope is continuous with ER, so ER measurements near nucleus can be suspicious but not invalid:

```python
"Nuclei_Intensity_Mean_ER" → SUSPICIOUS (nuclear envelope is ER)
```

### 3. Whole Cell vs Compartments

```python
# Same channel, different compartments
"Cells_Intensity_Mean_Mito" → VALID
"Cytoplasm_Intensity_Mean_Mito" → VALID
"Nuclei_Intensity_Mean_Mito" → INVALID
```

### 4. Unknown Channels

Channels not in the rules or GO mapping:

```python
"Nuclei_Intensity_Mean_UnknownMarker" → VALID (assume generic)
```

**Default behavior:** Unknown channels are treated as generic markers (valid everywhere).

---

## Troubleshooting

### Issue: Too many features marked as SUSPICIOUS

**Solution:** Review your rules and adjust `suspicious` → `allowed` if appropriate for your experiment.

### Issue: GO validation is slow

**Solution:** Use `--no-go` flag for rule-based validation only.

### Issue: Custom marker not recognized

**Solution:** Add it to both `compartment_rules.yaml` AND `channel_to_go_mapping()` in `go_fetcher.py`.

---

## Best Practices

1. **Review suspicious features manually** - They may be valid in your specific context
2. **Update rules for your experiment** - Cell-type specific localizations may differ
3. **Use GO validation when possible** - More comprehensive than rules alone
4. **Filter invalid features** - Remove biologically impossible features before analysis
5. **Document custom rules** - If you modify rules, document why

---

## References

- **Gene Ontology Consortium**: http://geneontology.org/
- **CellProfiler Documentation**: https://cellprofiler-manual.s3.amazonaws.com/
- **GO Cellular Component Terms**: http://geneontology.org/docs/cellular-component/

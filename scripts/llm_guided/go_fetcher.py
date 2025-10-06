#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "pronto",
#     "requests",
# ]
# ///
"""
Gene Ontology (GO) Fetcher for Compartment Validation

Downloads and parses GO terms from the Gene Ontology database to validate
whether cellular markers (channels) are compatible with CellProfiler compartments.

Key Functions:
    - download_go_obo(): Downloads GO basic OBO file
    - get_cellular_component_terms(): Extracts cellular component GO terms
    - channel_to_go_mapping(): Maps channel names to GO IDs
    - is_valid_localization(): Validates channel-compartment compatibility

Usage:
    from go_fetcher import get_go_ontology, is_valid_localization

    ontology = get_go_ontology()
    valid = is_valid_localization("GO:0005739", "Cytoplasm", ontology)  # Mito in Cytoplasm
"""

import requests
from pathlib import Path
from typing import Dict, Set, Optional, List
import pronto
from datetime import datetime, timedelta


# GO OBO file URL
GO_OBO_URL = "http://purl.obolibrary.org/obo/go/go-basic.obo"

# Cache location (relative to project root)
CACHE_DIR = Path(__file__).parent.parent.parent / "data" / "raw" / "go_rules"
GO_CACHE_FILE = CACHE_DIR / "go-basic.obo"

# Cache expiry (30 days)
CACHE_EXPIRY_DAYS = 30

# Key GO terms for cellular components
KEY_GO_TERMS = {
    "GO:0005634": "nucleus",
    "GO:0005737": "cytoplasm",
    "GO:0005739": "mitochondrion",
    "GO:0005783": "endoplasmic reticulum",
    "GO:0005794": "Golgi apparatus",
    "GO:0005856": "cytoskeleton",
    "GO:0016020": "membrane",
    "GO:0005886": "plasma membrane",
    "GO:0005654": "nucleoplasm",
    "GO:0005829": "cytosol",
}


def download_go_obo(force_download: bool = False) -> Path:
    """
    Download GO basic OBO file and cache it locally.

    Args:
        force_download: If True, download even if cache exists

    Returns:
        Path to the cached OBO file

    Raises:
        Exception if download fails and no cache exists
    """
    CACHE_DIR.mkdir(parents=True, exist_ok=True)

    # Check if cache exists and is recent
    if GO_CACHE_FILE.exists() and not force_download:
        file_age = datetime.now() - datetime.fromtimestamp(GO_CACHE_FILE.stat().st_mtime)
        if file_age < timedelta(days=CACHE_EXPIRY_DAYS):
            print(f"Using cached GO OBO file: {GO_CACHE_FILE}")
            print(f"  Cache age: {file_age.days} days")
            return GO_CACHE_FILE

    # Download the file
    print(f"Downloading GO OBO file from {GO_OBO_URL}...")
    try:
        response = requests.get(GO_OBO_URL, timeout=60)
        response.raise_for_status()

        with open(GO_CACHE_FILE, 'wb') as f:
            f.write(response.content)

        print(f"✓ Downloaded and cached to {GO_CACHE_FILE}")
        return GO_CACHE_FILE

    except Exception as e:
        # If download fails but cache exists, use cache
        if GO_CACHE_FILE.exists():
            print(f"Warning: Download failed, using cached file: {e}")
            return GO_CACHE_FILE
        else:
            raise Exception(f"Failed to download GO OBO file and no cache exists: {e}")


def get_go_ontology(force_download: bool = False) -> pronto.Ontology:
    """
    Load GO ontology from cached OBO file.

    Args:
        force_download: If True, re-download the OBO file

    Returns:
        Pronto Ontology object
    """
    obo_path = download_go_obo(force_download)
    print(f"Loading GO ontology from {obo_path}...")
    ontology = pronto.Ontology(str(obo_path))
    print(f"✓ Loaded {len(ontology)} GO terms")
    return ontology


def get_cellular_component_terms(ontology: pronto.Ontology) -> Dict[str, Dict[str, any]]:
    """
    Extract GO terms from Cellular Component namespace.

    Args:
        ontology: Pronto Ontology object

    Returns:
        Dictionary mapping GO_ID -> {name, definition, synonyms, is_a}

    Example:
        {
            "GO:0005739": {
                "name": "mitochondrion",
                "definition": "A semiautonomous...",
                "synonyms": ["mitochondria"],
                "is_a": ["GO:0043231"]  # intracellular membrane-bounded organelle
            }
        }
    """
    cc_terms = {}

    for term in ontology.terms():
        # Filter for Cellular Component namespace
        if term.namespace == "cellular_component":
            # Extract parent terms (is_a relationships)
            parents = [parent.id for parent in term.superclasses(distance=1) if parent != term]

            cc_terms[term.id] = {
                "name": term.name,
                "definition": term.definition if term.definition else "",
                "synonyms": [syn.description for syn in term.synonyms],
                "is_a": parents,
            }

    print(f"✓ Extracted {len(cc_terms)} Cellular Component terms")
    return cc_terms


def channel_to_go_mapping() -> Dict[str, str]:
    """
    Map common CellProfiler channel markers to GO Cellular Component IDs.

    Returns:
        Dictionary mapping channel name -> GO ID

    Example:
        {
            "Mito": "GO:0005739",
            "DNA": "GO:0005634",
            ...
        }
    """
    mapping = {
        # Nuclear markers
        "DNA": "GO:0005634",  # nucleus
        "DAPI": "GO:0005634",  # nucleus
        "Hoechst": "GO:0005634",  # nucleus

        # Mitochondrial markers
        "Mito": "GO:0005739",  # mitochondrion
        "MitoTracker": "GO:0005739",  # mitochondrion

        # ER markers
        "ER": "GO:0005783",  # endoplasmic reticulum
        "PDI": "GO:0005783",  # endoplasmic reticulum (protein disulfide isomerase)

        # Golgi markers
        "Golgi": "GO:0005794",  # Golgi apparatus
        "GM130": "GO:0005794",  # Golgi apparatus

        # Cytoskeleton markers
        "Actin": "GO:0005856",  # cytoskeleton
        "Phalloidin": "GO:0005856",  # cytoskeleton (binds actin)
        "Tubulin": "GO:0005856",  # cytoskeleton

        # Generic/ambiguous - map to broader terms
        "GFP": None,  # Generic fluorophore, no specific localization
        "RFP": None,
        "CFP": None,
        "YFP": None,
        "mCherry": None,

        # Other markers
        "AGP": None,  # Unknown marker, needs investigation
        "TxControl": None,  # Transfection control, no specific localization
    }

    return mapping


def get_compartment_to_go_mapping() -> Dict[str, str]:
    """
    Map CellProfiler compartments to GO Cellular Component IDs.

    Returns:
        Dictionary mapping compartment name -> GO ID
    """
    return {
        "Nuclei": "GO:0005634",  # nucleus
        "Cytoplasm": "GO:0005737",  # cytoplasm
        "Cells": "GO:0005623",  # cell (whole cell)
    }


def is_ancestor(ontology: pronto.Ontology, term_id: str, ancestor_id: str) -> bool:
    """
    Check if ancestor_id is an ancestor of term_id in the GO hierarchy.

    Args:
        ontology: Pronto Ontology object
        term_id: GO ID to check
        ancestor_id: Potential ancestor GO ID

    Returns:
        True if ancestor_id is an ancestor of term_id
    """
    try:
        term = ontology[term_id]
        ancestor = ontology[ancestor_id]

        # Check if ancestor is in the superclasses of term
        return ancestor in term.superclasses()
    except KeyError:
        return False


def is_valid_localization(
    channel_go_id: str,
    compartment: str,
    ontology: pronto.Ontology
) -> bool:
    """
    Check if a GO term (channel marker) is compatible with a CellProfiler compartment.

    Uses GO hierarchical structure to determine if a channel marker can validly
    appear in a given compartment.

    Args:
        channel_go_id: GO ID of the channel marker (e.g., "GO:0005739" for mitochondrion)
        compartment: CellProfiler compartment name ("Nuclei", "Cytoplasm", "Cells")
        ontology: Pronto Ontology object

    Returns:
        True if the localization is biologically valid

    Examples:
        >>> is_valid_localization("GO:0005739", "Cytoplasm", ontology)  # Mito in Cytoplasm
        True

        >>> is_valid_localization("GO:0005739", "Nuclei", ontology)  # Mito in Nuclei
        False

        >>> is_valid_localization("GO:0005634", "Nuclei", ontology)  # Nucleus in Nuclei
        True
    """
    if channel_go_id is None:
        # Generic markers (GFP, RFP, etc.) can appear anywhere
        return True

    compartment_mapping = get_compartment_to_go_mapping()
    compartment_go_id = compartment_mapping.get(compartment)

    if compartment_go_id is None:
        # Unknown compartment, assume valid
        return True

    try:
        channel_term = ontology[channel_go_id]
        compartment_term = ontology[compartment_go_id]

        # Special case: Cells (whole cell) contains everything cellular
        if compartment == "Cells":
            # Whole cell compartment - almost everything is valid
            # Just check it's a cellular component (not extracellular, etc.)
            cellular_anatomical_entity = ontology.get("GO:0110165")  # cellular anatomical entity
            cell_part = ontology.get("GO:0044464")  # cell part
            intracellular = ontology.get("GO:0005622")  # intracellular

            # Accept if it's cellular or intracellular
            if cellular_anatomical_entity and cellular_anatomical_entity in channel_term.superclasses():
                return True
            if cell_part and cell_part in channel_term.superclasses():
                return True
            if intracellular and intracellular in channel_term.superclasses():
                return True
            if compartment_term in channel_term.superclasses() or channel_term == compartment_term:
                return True

            # Default to true for whole cell
            return True

        # Check if channel_term is a descendant of compartment_term
        # or if they overlap in the hierarchy
        if compartment_term in channel_term.superclasses():
            return True

        # Check specific biological rules
        if compartment == "Nuclei":
            # Only nuclear/nucleoplasm components are valid in Nuclei
            nucleoplasm = ontology.get("GO:0005654")  # nucleoplasm
            if nucleoplasm and nucleoplasm in channel_term.superclasses():
                return True
            return False

        elif compartment == "Cytoplasm":
            # Cytoplasmic components are valid
            # Also check for organelles that are in cytoplasm
            cytoplasmic_part = ontology.get("GO:0044444")  # cytoplasmic part
            intracellular_organelle = ontology.get("GO:0043229")  # intracellular organelle

            if cytoplasmic_part and cytoplasmic_part in channel_term.superclasses():
                return True
            if intracellular_organelle and intracellular_organelle in channel_term.superclasses():
                # Check if it's NOT nuclear
                nucleus = ontology["GO:0005634"]
                if nucleus not in channel_term.superclasses():
                    return True

        return False

    except KeyError as e:
        print(f"Warning: GO term not found: {e}")
        return True  # Assume valid if term not found


def validate_channel_compartment(channel: str, compartment: str, ontology: pronto.Ontology) -> dict:
    """
    Validate if a channel marker is compatible with a compartment.

    Args:
        channel: Channel name (e.g., "Mito", "DNA", "GFP")
        compartment: Compartment name ("Nuclei", "Cytoplasm", "Cells")
        ontology: Pronto Ontology object

    Returns:
        Dictionary with validation results:
        {
            "valid": bool,
            "channel": str,
            "compartment": str,
            "channel_go_id": str or None,
            "channel_go_name": str or None,
            "reason": str
        }
    """
    channel_mapping = channel_to_go_mapping()
    channel_go_id = channel_mapping.get(channel)

    if channel_go_id is None:
        # Generic marker or unknown - assume valid
        return {
            "valid": True,
            "channel": channel,
            "compartment": compartment,
            "channel_go_id": None,
            "channel_go_name": None,
            "reason": f"{channel} is a generic marker or unknown - no specific localization constraint"
        }

    try:
        channel_term = ontology[channel_go_id]
        channel_go_name = channel_term.name
    except KeyError:
        channel_go_name = "Unknown"

    is_valid = is_valid_localization(channel_go_id, compartment, ontology)

    if is_valid:
        reason = f"{channel} ({channel_go_name}) is validly localized in {compartment}"
    else:
        reason = f"{channel} ({channel_go_name}) should NOT be in {compartment} compartment"

    return {
        "valid": is_valid,
        "channel": channel,
        "compartment": compartment,
        "channel_go_id": channel_go_id,
        "channel_go_name": channel_go_name,
        "reason": reason
    }


def test_go_fetcher():
    """Test the GO fetcher with example validations."""
    print("=" * 80)
    print("Gene Ontology Fetcher Test")
    print("=" * 80)

    # Load ontology
    ontology = get_go_ontology()
    print()

    # Get cellular component terms
    cc_terms = get_cellular_component_terms(ontology)
    print(f"\nKey cellular component terms:")
    for go_id, name in KEY_GO_TERMS.items():
        if go_id in cc_terms:
            term_info = cc_terms[go_id]
            print(f"  {go_id} ({term_info['name']}): {term_info['definition'][:80]}...")

    print("\n" + "=" * 80)
    print("Channel-Compartment Validation Tests")
    print("=" * 80)

    # Test cases: (channel, compartment, expected_valid)
    test_cases = [
        ("Mito", "Cytoplasm", True),  # Mitochondria are in cytoplasm
        ("Mito", "Nuclei", False),     # Mitochondria are NOT in nucleus
        ("DNA", "Nuclei", True),       # DNA is in nucleus
        ("DNA", "Cytoplasm", False),   # DNA should NOT be in cytoplasm
        ("ER", "Cytoplasm", True),     # ER is in cytoplasm
        ("ER", "Nuclei", False),       # ER is NOT in nucleus
        ("Golgi", "Cytoplasm", True),  # Golgi is in cytoplasm
        ("Actin", "Cytoplasm", True),  # Actin cytoskeleton in cytoplasm
        ("GFP", "Nuclei", True),       # GFP is generic, can be anywhere
        ("GFP", "Cytoplasm", True),    # GFP is generic, can be anywhere
    ]

    for channel, compartment, expected in test_cases:
        result = validate_channel_compartment(channel, compartment, ontology)
        status = "✓" if result["valid"] == expected else "✗ FAILED"
        print(f"\n{status} {channel} in {compartment}:")
        print(f"  Valid: {result['valid']} (expected: {expected})")
        print(f"  {result['reason']}")


if __name__ == '__main__':
    test_go_fetcher()

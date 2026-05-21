"""
GEMCurator-AI Model I/O
=========================
Unified model loading supporting multiple formats.

Supported formats:
- SBML (.xml, .sbml)
- JSON (.json)
- YAML (.yml, .yaml) — COBRApy YAML format
- MAT (.mat) — MATLAB format

Usage:
    from modules.model_io import load_model
    model = load_model("path/to/model.xml")
    model = load_model("path/to/model.json")
"""

import os
from pathlib import Path

import cobra


def detect_format(filepath: str) -> str:
    """Detect model format from file extension."""
    ext = Path(filepath).suffix.lower()
    format_map = {
        ".xml": "sbml",
        ".sbml": "sbml",
        ".json": "json",
        ".yml": "yaml",
        ".yaml": "yaml",
        ".mat": "mat",
    }
    fmt = format_map.get(ext)
    if not fmt:
        raise ValueError(f"Unsupported model format: {ext} (file: {filepath})")
    return fmt


def load_model(filepath: str, format: str = None) -> cobra.Model:
    """
    Load a metabolic model from file.

    Args:
        filepath: Path to model file
        format: Force format (sbml/json/yaml/mat). Auto-detected if None.

    Returns:
        cobra.Model instance
    """
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"Model file not found: {filepath}")

    fmt = format or detect_format(filepath)

    if fmt == "sbml":
        model = cobra.io.read_sbml_model(filepath)
    elif fmt == "json":
        model = cobra.io.load_json_model(filepath)
    elif fmt == "yaml":
        model = cobra.io.load_yaml_model(filepath)
    elif fmt == "mat":
        model = cobra.io.load_matlab_model(filepath)
    else:
        raise ValueError(f"Unsupported format: {fmt}")

    return model


def save_model(model: cobra.Model, filepath: str, format: str = None):
    """
    Save a metabolic model to file.

    Args:
        model: cobra.Model instance
        filepath: Output path
        format: Force format. Auto-detected if None.
    """
    fmt = format or detect_format(filepath)

    if fmt == "sbml":
        cobra.io.write_sbml_model(model, filepath)
    elif fmt == "json":
        cobra.io.save_json_model(model, filepath)
    elif fmt == "yaml":
        cobra.io.save_yaml_model(model, filepath)
    elif fmt == "mat":
        cobra.io.save_matlab_model(model, filepath)
    else:
        raise ValueError(f"Unsupported format: {fmt}")

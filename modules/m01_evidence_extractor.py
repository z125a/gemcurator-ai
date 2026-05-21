"""
Module 01: Evidence Extractor
=============================
Load an SBML model and extract reaction-level evidence inventory.

For each reaction, extracts:
- Reaction ID, name, subsystem
- GPR (gene-protein-reaction) rule
- Stoichiometry (reactants → products)
- SBO term (if present)
- Notes/annotations
- MIRIAM identifiers (KEGG, MetaCyc, BiGG, EC number, etc.)
- Bounds (lower/upper)
- Reversibility

Output: CSV table (evidence_inventory.csv)

Usage:
    python -m modules.m01_evidence_extractor
    python -m modules.m01_evidence_extractor --config config.yaml
"""

import argparse
import os
import sys
from pathlib import Path

import cobra
import pandas as pd
import yaml


def load_config(config_path: str = "config.yaml") -> dict:
    """Load YAML configuration."""
    with open(config_path, "r") as f:
        return yaml.safe_load(f)


def load_model(model_path: str) -> cobra.Model:
    """Load SBML model using COBRApy."""
    if not os.path.exists(model_path):
        raise FileNotFoundError(f"Model not found: {model_path}")
    model = cobra.io.read_sbml_model(model_path)
    print(f"  Loaded model: {model.id}")
    print(f"  Reactions: {len(model.reactions)}")
    print(f"  Metabolites: {len(model.metabolites)}")
    print(f"  Genes: {len(model.genes)}")
    return model


def extract_miriam_annotations(reaction) -> dict:
    """Extract MIRIAM-style annotations from reaction annotation dict."""
    miriam = {}
    if hasattr(reaction, "annotation") and reaction.annotation:
        for key, value in reaction.annotation.items():
            if isinstance(value, list):
                miriam[key] = "; ".join(str(v) for v in value)
            else:
                miriam[key] = str(value)
    return miriam


def extract_stoichiometry(reaction) -> str:
    """Format reaction stoichiometry as string."""
    reactants = " + ".join(
        f"{abs(v)} {m.id}" if abs(v) != 1 else m.id
        for m, v in reaction.metabolites.items()
        if v < 0
    )
    products = " + ".join(
        f"{v} {m.id}" if v != 1 else m.id
        for m, v in reaction.metabolites.items()
        if v > 0
    )
    arrow = "<=>" if reaction.reversibility else "-->"
    return f"{reactants} {arrow} {products}"


def classify_evidence_level(reaction) -> str:
    """
    Classify evidence level for a reaction.
    
    Levels:
    - GENOMIC: Has GPR rule (genome-based evidence)
    - ANNOTATED: Has external DB annotations but no GPR
    - GAP_FILL: No GPR, no annotations (likely gap-filled)
    - EXCHANGE: Exchange/demand/sink reaction
    """
    rxn_id = reaction.id

    # Exchange/demand/sink reactions
    if rxn_id.startswith("EX_") or rxn_id.startswith("DM_") or rxn_id.startswith("SK_"):
        return "EXCHANGE"

    has_gpr = bool(reaction.gene_reaction_rule and reaction.gene_reaction_rule.strip())
    has_annotation = bool(reaction.annotation)

    if has_gpr:
        return "GENOMIC"
    elif has_annotation:
        return "ANNOTATED"
    else:
        return "GAP_FILL"


def extract_evidence_inventory(model: cobra.Model, config: dict) -> pd.DataFrame:
    """Extract evidence inventory for all reactions."""
    settings = config.get("modules", {}).get("evidence_extractor", {})

    records = []
    for rxn in model.reactions:
        record = {
            "reaction_id": rxn.id,
            "reaction_name": rxn.name or "",
            "subsystem": rxn.subsystem or "",
            "stoichiometry": extract_stoichiometry(rxn),
            "reversible": rxn.reversibility,
            "lower_bound": rxn.lower_bound,
            "upper_bound": rxn.upper_bound,
        }

        # GPR
        if settings.get("extract_gpr", True):
            record["gpr_rule"] = rxn.gene_reaction_rule or ""
            record["gene_count"] = len(rxn.genes)

        # SBO term
        if settings.get("extract_sbo", True):
            sbo = rxn.annotation.get("sbo", "") if rxn.annotation else ""
            record["sbo_term"] = sbo

        # Notes
        if settings.get("extract_notes", True):
            notes = ""
            if hasattr(rxn, "notes") and rxn.notes:
                notes = str(rxn.notes)
            record["notes"] = notes

        # MIRIAM annotations
        if settings.get("extract_miriam", True):
            miriam = extract_miriam_annotations(rxn)
            record["kegg_reaction"] = miriam.get("kegg.reaction", "")
            record["metacyc_reaction"] = miriam.get("metacyc.reaction", "")
            record["bigg_reaction"] = miriam.get("bigg.reaction", "")
            record["ec_number"] = miriam.get("ec-code", "")
            record["annotation_count"] = len(miriam)

        # Evidence classification
        record["evidence_level"] = classify_evidence_level(rxn)

        records.append(record)

    df = pd.DataFrame(records)
    return df


def generate_summary(df: pd.DataFrame) -> str:
    """Generate a text summary of the evidence inventory."""
    lines = []
    lines.append("=" * 60)
    lines.append("GEMCurator-AI — Module 01: Evidence Inventory Summary")
    lines.append("=" * 60)
    lines.append(f"Total reactions: {len(df)}")
    lines.append("")

    # Evidence level breakdown
    lines.append("Evidence Level Breakdown:")
    for level, count in df["evidence_level"].value_counts().items():
        pct = 100 * count / len(df)
        lines.append(f"  {level:12s}: {count:4d} ({pct:5.1f}%)")
    lines.append("")

    # GPR coverage
    if "gpr_rule" in df.columns:
        has_gpr = (df["gpr_rule"] != "").sum()
        lines.append(f"GPR coverage: {has_gpr}/{len(df)} ({100*has_gpr/len(df):.1f}%)")

    # Annotation coverage
    if "annotation_count" in df.columns:
        has_ann = (df["annotation_count"] > 0).sum()
        lines.append(f"Annotated reactions: {has_ann}/{len(df)} ({100*has_ann/len(df):.1f}%)")

    # Subsystem coverage
    if "subsystem" in df.columns:
        has_sub = (df["subsystem"] != "").sum()
        lines.append(f"Subsystem assigned: {has_sub}/{len(df)} ({100*has_sub/len(df):.1f}%)")

    lines.append("")
    lines.append("Top subsystems:")
    top_sub = df[df["subsystem"] != ""]["subsystem"].value_counts().head(10)
    for sub, count in top_sub.items():
        lines.append(f"  {sub}: {count}")

    lines.append("=" * 60)
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description="Module 01: Evidence Extractor")
    parser.add_argument("--config", default="config.yaml", help="Path to config.yaml")
    args = parser.parse_args()

    # Load config
    config_path = Path(args.config)
    if not config_path.exists():
        print(f"ERROR: Config not found: {config_path}")
        sys.exit(1)

    config = load_config(str(config_path))
    print(f"[M01] Evidence Extractor — GEMCurator-AI v{config['project']['version']}")
    print()

    # Resolve model path relative to config file location
    model_path = config["model"]["path"]
    if not os.path.isabs(model_path):
        model_path = str(config_path.parent / model_path)

    # Load model
    print("[1/3] Loading model...")
    model = load_model(model_path)
    print()

    # Extract evidence
    print("[2/3] Extracting evidence inventory...")
    df = extract_evidence_inventory(model, config)
    print(f"  Extracted {len(df)} reaction records")
    print()

    # Save output
    print("[3/3] Saving output...")
    output_dir = config_path.parent / config["output"]["base_dir"]
    output_dir.mkdir(parents=True, exist_ok=True)

    output_csv = config_path.parent / config["output"]["evidence_table"]
    df.to_csv(output_csv, index=False)
    print(f"  Saved: {output_csv}")

    # Print summary
    summary = generate_summary(df)
    print()
    print(summary)

    # Save summary
    summary_path = output_dir / "m01_summary.txt"
    with open(summary_path, "w") as f:
        f.write(summary)
    print(f"\n  Summary saved: {summary_path}")


if __name__ == "__main__":
    main()

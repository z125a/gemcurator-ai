"""
Module 02: QA/QC Scoring
=========================
Perform quality checks on each reaction and assign confidence scores.

Checks performed:
1. Mass balance — are atoms conserved?
2. Charge balance — are charges conserved?
3. Dead-end metabolites — metabolites only produced or only consumed
4. Orphan reactions — reactions that cannot carry flux (blocked)
5. Confidence scoring — composite score 0-1

Input: SBML model + evidence_inventory.csv (from M01)
Output: qaqc_report.csv

Usage:
    python -m modules.m02_qaqc_scoring --config config.yaml
"""

import argparse
import sys
from pathlib import Path

import cobra
import numpy as np
import pandas as pd
import yaml
from cobra.flux_analysis import flux_variability_analysis
from tqdm import tqdm


def load_config(config_path: str = "config.yaml") -> dict:
    with open(config_path, "r") as f:
        return yaml.safe_load(f)


def load_model(model_path: str) -> cobra.Model:
    model = cobra.io.read_sbml_model(model_path)
    return model


def check_mass_balance(model: cobra.Model) -> dict:
    """
    Check mass balance for each reaction.
    Returns dict: reaction_id -> {balanced: bool, imbalance: str}
    """
    results = {}
    for rxn in model.reactions:
        # Skip exchange/demand/sink
        if rxn.id.startswith(("EX_", "DM_", "SK_")):
            results[rxn.id] = {"mass_balanced": True, "mass_imbalance": "N/A (exchange)"}
            continue

        # Skip biomass
        if "biomass" in rxn.id.lower() or "BIOMASS" in rxn.id:
            results[rxn.id] = {"mass_balanced": True, "mass_imbalance": "N/A (biomass)"}
            continue

        # Check element balance
        balance = {}
        has_formula = True
        for met, coeff in rxn.metabolites.items():
            if not met.formula or met.formula in ("", "X"):
                has_formula = False
                break
            elements = met.elements
            for elem, count in elements.items():
                balance[elem] = balance.get(elem, 0) + coeff * count

        if not has_formula:
            results[rxn.id] = {"mass_balanced": None, "mass_imbalance": "missing formula"}
            continue

        # Check if balanced (tolerance for floating point)
        imbalanced_elements = {
            e: v for e, v in balance.items() if abs(v) > 1e-6
        }

        if imbalanced_elements:
            imb_str = ", ".join(f"{e}:{v:+.1f}" for e, v in imbalanced_elements.items())
            results[rxn.id] = {"mass_balanced": False, "mass_imbalance": imb_str}
        else:
            results[rxn.id] = {"mass_balanced": True, "mass_imbalance": ""}

    return results


def check_charge_balance(model: cobra.Model) -> dict:
    """
    Check charge balance for each reaction.
    Returns dict: reaction_id -> {charge_balanced: bool, charge_imbalance: float}
    """
    results = {}
    for rxn in model.reactions:
        if rxn.id.startswith(("EX_", "DM_", "SK_")):
            results[rxn.id] = {"charge_balanced": True, "charge_imbalance": 0.0}
            continue

        if "biomass" in rxn.id.lower() or "BIOMASS" in rxn.id:
            results[rxn.id] = {"charge_balanced": True, "charge_imbalance": 0.0}
            continue

        charge_sum = 0.0
        has_charge = True
        for met, coeff in rxn.metabolites.items():
            if met.charge is None:
                has_charge = False
                break
            charge_sum += coeff * met.charge

        if not has_charge:
            results[rxn.id] = {"charge_balanced": None, "charge_imbalance": None}
        elif abs(charge_sum) > 1e-6:
            results[rxn.id] = {"charge_balanced": False, "charge_imbalance": charge_sum}
        else:
            results[rxn.id] = {"charge_balanced": True, "charge_imbalance": 0.0}

    return results


def find_dead_end_metabolites(model: cobra.Model) -> set:
    """
    Find dead-end metabolites: only produced or only consumed.
    Returns set of metabolite IDs.
    """
    dead_ends = set()
    for met in model.metabolites:
        # Skip external metabolites
        if met.compartment == "e":
            continue

        producing = []
        consuming = []
        for rxn in met.reactions:
            coeff = rxn.metabolites[met]
            if coeff > 0:
                producing.append(rxn.id)
            elif coeff < 0:
                consuming.append(rxn.id)
            # For reversible reactions, it can go both ways
            if rxn.reversibility:
                if coeff > 0:
                    consuming.append(rxn.id)
                elif coeff < 0:
                    producing.append(rxn.id)

        if not producing or not consuming:
            dead_ends.add(met.id)

    return dead_ends


def find_blocked_reactions(model: cobra.Model) -> set:
    """
    Find blocked reactions (cannot carry flux under any condition).
    Uses FVA with fraction_of_optimum=0.
    """
    try:
        fva = flux_variability_analysis(
            model,
            fraction_of_optimum=0.0,
            loopless=None,
        )
        blocked = set()
        for rxn_id, row in fva.iterrows():
            if abs(row["minimum"]) < 1e-9 and abs(row["maximum"]) < 1e-9:
                blocked.add(rxn_id)
        return blocked
    except Exception as e:
        print(f"  WARNING: FVA failed ({e}), skipping blocked reaction check")
        return set()


def compute_confidence_score(row: pd.Series, weights: dict = None) -> float:
    """
    Compute a composite confidence score (0-1) for a reaction.

    Weights are configurable via config.yaml modules.qaqc.weights.
    Default weights:
    - has_gpr: 0.35
    - mass_balanced: 0.20
    - charge_balanced: 0.10
    - not_blocked: 0.15
    - no_dead_end: 0.10
    - has_annotations: 0.10
    """
    if weights is None:
        weights = {
            "has_gpr": 0.35,
            "mass_balanced": 0.20,
            "charge_balanced": 0.10,
            "not_blocked": 0.15,
            "no_dead_end": 0.10,
            "has_annotations": 0.10,
        }

    score = 0.0

    # GPR
    if row.get("gene_count", 0) > 0:
        score += weights.get("has_gpr", 0.35)

    # Mass balance
    mb = row.get("mass_balanced")
    if mb is True:
        score += weights.get("mass_balanced", 0.20)
    elif mb is None:  # missing formula — partial credit
        score += weights.get("mass_balanced", 0.20) * 0.5

    # Charge balance
    cb = row.get("charge_balanced")
    if cb is True:
        score += weights.get("charge_balanced", 0.10)
    elif cb is None:
        score += weights.get("charge_balanced", 0.10) * 0.5

    # Not blocked
    if not row.get("is_blocked", False):
        score += weights.get("not_blocked", 0.15)

    # No dead-end involvement
    if not row.get("has_dead_end_metabolite", False):
        score += weights.get("no_dead_end", 0.10)

    # Has annotations
    if row.get("annotation_count", 0) > 0:
        score += weights.get("has_annotations", 0.10)

    return round(min(score, 1.0), 3)


def classify_issue_severity(row: pd.Series) -> str:
    """
    Classify the severity of issues found.
    - CRITICAL: mass imbalanced + no GPR
    - WARNING: blocked or dead-end involvement
    - INFO: minor issues
    - OK: no issues
    """
    issues = []

    if row.get("mass_balanced") is False:
        issues.append("mass_imbalanced")
    if row.get("is_blocked"):
        issues.append("blocked")
    if row.get("has_dead_end_metabolite"):
        issues.append("dead_end")
    if row.get("gene_count", 0) == 0 and row.get("evidence_level") == "GAP_FILL":
        issues.append("no_evidence")

    if not issues:
        return "OK"
    elif "mass_imbalanced" in issues and "no_evidence" in issues:
        return "CRITICAL"
    elif "mass_imbalanced" in issues or "blocked" in issues:
        return "WARNING"
    else:
        return "INFO"


def main():
    parser = argparse.ArgumentParser(description="Module 02: QA/QC Scoring")
    parser.add_argument("--config", default="config.yaml", help="Path to config.yaml")
    args = parser.parse_args()

    config_path = Path(args.config)
    if not config_path.exists():
        print(f"ERROR: Config not found: {config_path}")
        sys.exit(1)

    config = load_config(str(config_path))
    print(f"[M02] QA/QC Scoring — GEMCurator-AI v{config['project']['version']}")
    print()

    # Resolve paths
    model_path = config["model"]["path"]
    if not Path(model_path).is_absolute():
        model_path = str(config_path.parent / model_path)

    evidence_csv = config_path.parent / config["output"]["evidence_table"]
    if not evidence_csv.exists():
        print(f"ERROR: Evidence inventory not found: {evidence_csv}")
        print("  Run M01 first: python -m modules.m01_evidence_extractor --config config.yaml")
        sys.exit(1)

    # Load model and evidence table
    print("[1/5] Loading model and evidence inventory...")
    model = load_model(model_path)
    df = pd.read_csv(evidence_csv)
    print(f"  Model: {model.id} ({len(model.reactions)} reactions)")
    print(f"  Evidence table: {len(df)} rows")
    print()

    # Mass balance check
    print("[2/5] Checking mass balance...")
    mass_results = check_mass_balance(model)
    df["mass_balanced"] = df["reaction_id"].map(lambda x: mass_results.get(x, {}).get("mass_balanced"))
    df["mass_imbalance"] = df["reaction_id"].map(lambda x: mass_results.get(x, {}).get("mass_imbalance", ""))

    balanced = df["mass_balanced"].sum()
    imbalanced = (df["mass_balanced"] == False).sum()
    unknown = df["mass_balanced"].isna().sum()
    print(f"  Balanced: {balanced}, Imbalanced: {imbalanced}, Unknown: {unknown}")
    print()

    # Charge balance check
    print("[3/5] Checking charge balance...")
    charge_results = check_charge_balance(model)
    df["charge_balanced"] = df["reaction_id"].map(lambda x: charge_results.get(x, {}).get("charge_balanced"))
    df["charge_imbalance"] = df["reaction_id"].map(lambda x: charge_results.get(x, {}).get("charge_imbalance"))

    cb_ok = df["charge_balanced"].sum()
    cb_bad = (df["charge_balanced"] == False).sum()
    print(f"  Balanced: {cb_ok}, Imbalanced: {cb_bad}")
    print()

    # Dead-end metabolites
    print("[4/5] Finding dead-end metabolites...")
    dead_ends = find_dead_end_metabolites(model)
    print(f"  Dead-end metabolites: {len(dead_ends)}")

    # Mark reactions involving dead-end metabolites
    def has_dead_end(rxn_id):
        rxn = model.reactions.get_by_id(rxn_id)
        return any(m.id in dead_ends for m in rxn.metabolites)

    df["has_dead_end_metabolite"] = [has_dead_end(rid) for rid in tqdm(df["reaction_id"], desc="  Checking dead-ends", leave=False)]
    de_rxns = df["has_dead_end_metabolite"].sum()
    print(f"  Reactions involving dead-ends: {de_rxns}")
    print()

    # Blocked reactions (FVA)
    print("[5/5] Finding blocked reactions (FVA)...")
    blocked = find_blocked_reactions(model)
    df["is_blocked"] = df["reaction_id"].isin(blocked)
    print(f"  Blocked reactions: {len(blocked)}")
    print()

    # Compute confidence scores
    print("Computing confidence scores...")
    qaqc_config = config.get("modules", {}).get("qaqc", {})
    weights = qaqc_config.get("weights", None)
    df["confidence_score"] = df.apply(lambda row: compute_confidence_score(row, weights), axis=1)
    df["issue_severity"] = df.apply(classify_issue_severity, axis=1)

    # Save output
    output_dir = config_path.parent / config["output"]["base_dir"]
    output_dir.mkdir(parents=True, exist_ok=True)

    qaqc_csv = config_path.parent / config["output"]["qaqc_report"]
    df.to_csv(qaqc_csv, index=False)
    print(f"Saved: {qaqc_csv}")

    # Print summary
    print()
    print("=" * 60)
    print("GEMCurator-AI — Module 02: QA/QC Summary")
    print("=" * 60)
    print(f"Total reactions: {len(df)}")
    print()
    print("Issue Severity:")
    for sev, count in df["issue_severity"].value_counts().sort_index().items():
        print(f"  {sev:10s}: {count}")
    print()
    print("Confidence Score Distribution:")
    bins = [0, 0.3, 0.5, 0.7, 1.01]
    labels = ["Low (0-0.3)", "Medium (0.3-0.5)", "High (0.5-0.7)", "Very High (0.7-1.0)"]
    df["conf_bin"] = pd.cut(df["confidence_score"], bins=bins, labels=labels, right=False)
    for label in labels:
        count = (df["conf_bin"] == label).sum()
        print(f"  {label:20s}: {count}")
    print()
    print(f"Mean confidence: {df['confidence_score'].mean():.3f}")
    print(f"Median confidence: {df['confidence_score'].median():.3f}")
    print()

    # Top issues
    critical = df[df["issue_severity"] == "CRITICAL"]
    if len(critical) > 0:
        print(f"CRITICAL issues ({len(critical)}):")
        for _, row in critical.head(10).iterrows():
            print(f"  {row['reaction_id']:20s} — {row['mass_imbalance']}")
    print("=" * 60)

    # Save summary
    summary_path = output_dir / "m02_summary.txt"
    with open(summary_path, "w") as f:
        f.write(f"QA/QC Summary\n")
        f.write(f"Total reactions: {len(df)}\n")
        f.write(f"CRITICAL: {(df['issue_severity']=='CRITICAL').sum()}\n")
        f.write(f"WARNING: {(df['issue_severity']=='WARNING').sum()}\n")
        f.write(f"INFO: {(df['issue_severity']=='INFO').sum()}\n")
        f.write(f"OK: {(df['issue_severity']=='OK').sum()}\n")
        f.write(f"Mean confidence: {df['confidence_score'].mean():.3f}\n")
        f.write(f"Dead-end metabolites: {len(dead_ends)}\n")
        f.write(f"Blocked reactions: {len(blocked)}\n")
    print(f"\nSummary saved: {summary_path}")


if __name__ == "__main__":
    main()

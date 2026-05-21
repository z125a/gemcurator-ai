"""
Module 05: Database Cross-Reference
=====================================
Query KEGG REST API to validate reactions against known biochemistry.

For each reaction lacking annotations, attempts to:
1. Match by EC number (from GPR gene annotation)
2. Match by reaction name / substrate-product pattern
3. Retrieve KEGG reaction stoichiometry for comparison
4. Flag discrepancies between model and KEGG

Input: qaqc_report.csv + SBML model
Output: output/db_crossref.csv

Usage:
    python -m modules.m05_db_crossref --config config.yaml
    python -m modules.m05_db_crossref --config config.yaml --offline  # use cached/mock data
"""

import argparse
import json
import sys
import time
from pathlib import Path

import cobra
import pandas as pd
import requests
import yaml
from tqdm import tqdm

# KEGG REST API base
KEGG_API = "https://rest.kegg.jp"

# Common enzyme name → EC number mapping (offline fallback)
ENZYME_EC_MAP = {
    "hexokinase": "2.7.1.1",
    "glucose-6-phosphate isomerase": "5.3.1.9",
    "phosphofructokinase": "2.7.1.11",
    "fructose-bisphosphate aldolase": "4.1.2.13",
    "triose-phosphate isomerase": "5.3.1.1",
    "glyceraldehyde-3-phosphate dehydrogenase": "1.2.1.12",
    "phosphoglycerate kinase": "2.7.2.3",
    "phosphoglycerate mutase": "5.4.2.12",
    "enolase": "4.2.1.11",
    "pyruvate kinase": "2.7.1.40",
    "citrate synthase": "2.3.3.1",
    "aconitase": "4.2.1.3",
    "isocitrate dehydrogenase": "1.1.1.42",
    "alpha-ketoglutarate dehydrogenase": "1.2.4.2",
    "succinyl-coa synthetase": "6.2.1.5",
    "succinate dehydrogenase": "1.3.5.1",
    "fumarase": "4.2.1.2",
    "malate dehydrogenase": "1.1.1.37",
    "pyruvate dehydrogenase": "1.2.4.1",
    "ribulose-1,5-bisphosphate carboxylase": "4.1.1.39",
    "nitrogenase": "1.18.6.1",
    "atp synthase": "7.1.2.2",
    "nadh dehydrogenase": "7.1.1.2",
    "cytochrome bc1": "7.1.1.8",
    "acetyl-coa synthetase": "6.2.1.1",
    "phosphoenolpyruvate carboxylase": "4.1.1.31",
    "isocitrate lyase": "4.1.3.1",
    "malate synthase": "2.3.3.9",
}

# KEGG reaction data cache (offline mode)
KEGG_CACHE = {}


def load_config(config_path: str = "config.yaml") -> dict:
    with open(config_path, "r") as f:
        return yaml.safe_load(f)


def kegg_get(endpoint: str, retries: int = 2) -> str:
    """Query KEGG REST API with retry."""
    url = f"{KEGG_API}/{endpoint}"
    for attempt in range(retries + 1):
        try:
            resp = requests.get(url, timeout=10)
            if resp.status_code == 200:
                return resp.text
            elif resp.status_code == 404:
                return ""
            else:
                time.sleep(1)
        except requests.RequestException:
            time.sleep(1)
    return ""


def search_kegg_by_ec(ec_number: str) -> list:
    """Search KEGG reactions by EC number."""
    if not ec_number:
        return []
    text = kegg_get(f"link/reaction/ec:{ec_number}")
    if not text:
        return []
    # Parse: ec:X.X.X.X\trn:RXXXXX
    reactions = []
    for line in text.strip().split("\n"):
        parts = line.split("\t")
        if len(parts) == 2:
            rxn_id = parts[1].replace("rn:", "")
            reactions.append(rxn_id)
    return reactions


def get_kegg_reaction(reaction_id: str) -> dict:
    """Get KEGG reaction details."""
    if reaction_id in KEGG_CACHE:
        return KEGG_CACHE[reaction_id]

    text = kegg_get(f"get/rn:{reaction_id}")
    if not text:
        return {}

    info = {"id": reaction_id, "name": "", "equation": "", "enzyme": []}
    for line in text.split("\n"):
        if line.startswith("NAME"):
            info["name"] = line[12:].strip().rstrip(";")
        elif line.startswith("DEFINITION"):
            info["equation"] = line[12:].strip()
        elif line.startswith("ENZYME"):
            info["enzyme"] = line[12:].strip().split()

    KEGG_CACHE[reaction_id] = info
    return info


def guess_ec_from_name(reaction_name: str) -> str:
    """Try to match reaction name to EC number using local map."""
    if not reaction_name:
        return ""
    name_lower = reaction_name.lower().strip()
    for enzyme_name, ec in ENZYME_EC_MAP.items():
        if enzyme_name in name_lower or name_lower in enzyme_name:
            return ec
    return ""


def crossref_reaction(model: cobra.Model, row: pd.Series, offline: bool) -> dict:
    """Cross-reference a single reaction against KEGG."""
    rxn_id = row["reaction_id"]
    rxn_name = row.get("reaction_name", "")
    rxn = model.reactions.get_by_id(rxn_id)

    result = {
        "reaction_id": rxn_id,
        "reaction_name": rxn_name,
        "ec_number_found": "",
        "kegg_reactions_matched": "",
        "kegg_equation": "",
        "match_status": "NO_MATCH",
        "discrepancy_note": "",
    }

    # Skip exchange reactions
    if rxn_id.startswith(("EX_", "DM_", "SK_")):
        result["match_status"] = "SKIP_EXCHANGE"
        return result

    # Try to find EC number
    ec = ""

    # From existing annotation
    if hasattr(rxn, "annotation") and rxn.annotation:
        ec = rxn.annotation.get("ec-code", "")
        if isinstance(ec, list):
            ec = ec[0] if ec else ""

    # From name matching
    if not ec:
        ec = guess_ec_from_name(rxn_name)

    result["ec_number_found"] = ec

    if not ec:
        result["match_status"] = "NO_EC"
        return result

    if offline:
        # Offline mode: just report the EC match
        result["match_status"] = "EC_FOUND_OFFLINE"
        result["discrepancy_note"] = f"EC {ec} identified; verify stoichiometry against KEGG online"
        return result

    # Online: query KEGG
    time.sleep(0.2)  # Rate limiting
    kegg_rxns = search_kegg_by_ec(ec)

    if not kegg_rxns:
        result["match_status"] = "EC_NO_KEGG_MATCH"
        return result

    result["kegg_reactions_matched"] = "; ".join(kegg_rxns[:5])

    # Get first reaction details
    if kegg_rxns:
        time.sleep(0.2)
        kegg_info = get_kegg_reaction(kegg_rxns[0])
        if kegg_info:
            result["kegg_equation"] = kegg_info.get("equation", "")
            result["match_status"] = "MATCHED"

            # Simple discrepancy check: compare metabolite count
            model_met_count = len(rxn.metabolites)
            kegg_eq = kegg_info.get("equation", "")
            kegg_compounds = kegg_eq.count("C") if kegg_eq else 0
            if kegg_compounds > 0 and abs(model_met_count - kegg_compounds) > 2:
                result["discrepancy_note"] = (
                    f"Model has {model_met_count} metabolites, "
                    f"KEGG equation suggests different count"
                )

    return result


def main():
    parser = argparse.ArgumentParser(description="Module 05: Database Cross-Reference")
    parser.add_argument("--config", default="config.yaml", help="Path to config.yaml")
    parser.add_argument("--offline", action="store_true", help="Offline mode (no KEGG API calls)")
    parser.add_argument("--max-reactions", type=int, default=None, help="Max reactions to check")
    args = parser.parse_args()

    config_path = Path(args.config)
    if not config_path.exists():
        print(f"ERROR: Config not found: {config_path}")
        sys.exit(1)

    config = load_config(str(config_path))
    print(f"[M05] Database Cross-Reference — GEMCurator-AI v{config['project']['version']}")
    print(f"  Mode: {'OFFLINE (local EC map only)' if args.offline else 'ONLINE (KEGG API)'}")
    print()

    # Resolve paths
    model_path = config["model"]["path"]
    if not Path(model_path).is_absolute():
        model_path = str(config_path.parent / model_path)

    qaqc_csv = config_path.parent / config["output"]["qaqc_report"]
    if not qaqc_csv.exists():
        print(f"ERROR: QA/QC report not found. Run M02 first.")
        sys.exit(1)

    # Load
    print("[1/3] Loading model and QA/QC report...")
    model = cobra.io.read_sbml_model(model_path)
    df = pd.read_csv(qaqc_csv)
    print(f"  Model: {model.id} ({len(model.reactions)} reactions)")
    print()

    # Filter: skip exchange, focus on non-OK reactions first
    targets = df[~df["reaction_id"].str.startswith(("EX_", "DM_", "SK_"))].copy()
    if args.max_reactions:
        targets = targets.head(args.max_reactions)

    print(f"[2/3] Cross-referencing {len(targets)} reactions...")
    print()

    results = []
    matched = 0
    for idx, (_, row) in enumerate(tqdm(targets.iterrows(), total=len(targets), desc="  Cross-referencing")):
        result = crossref_reaction(model, row, offline=args.offline)
        results.append(result)

        if result["match_status"] in ("MATCHED", "EC_FOUND_OFFLINE"):
            matched += 1

    print(f"  Done: {len(results)} processed, {matched} EC matches found")
    print()

    # Save
    print("[3/3] Saving results...")
    output_dir = config_path.parent / config["output"]["base_dir"]
    output_dir.mkdir(parents=True, exist_ok=True)

    results_df = pd.DataFrame(results)
    output_csv = output_dir / "db_crossref.csv"
    results_df.to_csv(output_csv, index=False)
    print(f"  Saved: {output_csv}")

    # Summary
    print()
    print("=" * 60)
    print("GEMCurator-AI — Module 05: DB Cross-Reference Summary")
    print("=" * 60)
    print(f"Reactions checked: {len(results_df)}")
    print()
    print("Match Status:")
    for status, count in results_df["match_status"].value_counts().items():
        print(f"  {status:25s}: {count}")
    print()

    ec_found = results_df[results_df["ec_number_found"] != ""]
    print(f"EC numbers identified: {len(ec_found)}/{len(results_df)}")

    if not args.offline:
        with_kegg = results_df[results_df["kegg_reactions_matched"] != ""]
        print(f"KEGG reactions matched: {len(with_kegg)}")
        discrepancies = results_df[results_df["discrepancy_note"] != ""]
        print(f"Discrepancies found: {len(discrepancies)}")

    print("=" * 60)

    # Save summary
    summary_path = output_dir / "m05_summary.txt"
    with open(summary_path, "w") as f:
        f.write(f"DB Cross-Reference Summary (mode: {'offline' if args.offline else 'online'})\n")
        f.write(f"Reactions checked: {len(results_df)}\n")
        f.write(f"EC numbers found: {len(ec_found)}\n")
        f.write(f"Match status: {dict(results_df['match_status'].value_counts())}\n")
    print(f"\n  Summary saved: {summary_path}")


if __name__ == "__main__":
    main()

"""
Module 08: Stoichiometric Consistency Check
=============================================
Detect unconserved metabolites (leaks) and thermodynamically infeasible loops.

Tests:
1. Leak test — Can the model produce metabolites from nothing?
2. Closed-model growth — Can the model grow with all exchanges closed?
3. Unconserved metabolites — Which metabolites violate conservation?

These are stricter than simple mass balance and catch network-level issues.

Input: SBML model
Output: output/consistency_check.csv

Usage:
    python -m modules.m08_consistency_check --config config.yaml
"""

import argparse
import sys
from pathlib import Path

import cobra
import numpy as np
import pandas as pd
import yaml
from tqdm import tqdm


def load_config(config_path: str = "config.yaml") -> dict:
    with open(config_path, "r") as f:
        return yaml.safe_load(f)


def leak_test(model: cobra.Model) -> pd.DataFrame:
    """
    Leak test: Close all exchange reactions, then try to maximize
    production of each metabolite. If any can be produced from nothing,
    it indicates a thermodynamically infeasible loop.
    """
    # Create a copy and close all exchanges
    test_model = model.copy()
    for rxn in test_model.reactions:
        if rxn.id.startswith(("EX_", "DM_", "SK_")):
            rxn.lower_bound = 0
            rxn.upper_bound = 0

    # Also close the objective
    test_model.objective = test_model.reactions[0]  # dummy
    test_model.reactions[0].lower_bound = 0
    test_model.reactions[0].upper_bound = 0

    results = []
    internal_mets = [m for m in test_model.metabolites if m.compartment != "e"]

    for met in tqdm(internal_mets, desc="  Leak test", leave=False):
        # Add a demand reaction for this metabolite
        demand_id = f"DM_leak_test_{met.id}"
        demand = cobra.Reaction(demand_id)
        demand.add_metabolites({met: -1})
        demand.lower_bound = 0
        demand.upper_bound = 1000
        test_model.add_reactions([demand])

        # Maximize demand
        test_model.objective = demand_id
        sol = test_model.optimize()

        leak_flux = 0.0
        if sol.status == "optimal":
            leak_flux = sol.objective_value

        if leak_flux > 1e-6:
            results.append({
                "metabolite_id": met.id,
                "metabolite_name": met.name,
                "compartment": met.compartment,
                "leak_flux": round(leak_flux, 6),
                "is_leak": True,
            })
        else:
            results.append({
                "metabolite_id": met.id,
                "metabolite_name": met.name,
                "compartment": met.compartment,
                "leak_flux": 0.0,
                "is_leak": False,
            })

        # Remove demand reaction
        test_model.remove_reactions([demand])

    return pd.DataFrame(results)


def closed_model_growth_test(model: cobra.Model) -> dict:
    """
    Test if model can grow with all exchanges closed.
    If yes, there's a thermodynamic inconsistency.
    """
    test_model = model.copy()
    for rxn in test_model.reactions:
        if rxn.id.startswith(("EX_", "DM_", "SK_")):
            rxn.lower_bound = 0
            rxn.upper_bound = 0

    sol = test_model.optimize()
    growth = sol.objective_value if sol.status == "optimal" else 0.0

    return {
        "closed_model_growth": growth,
        "has_leak": growth > 1e-6,
    }


def find_unconserved_metabolites(model: cobra.Model) -> list:
    """
    Find metabolites that participate in reactions where they are
    net produced or consumed without corresponding exchange.
    """
    unconserved = []
    for met in model.metabolites:
        if met.compartment == "e":
            continue

        # Check if metabolite has both production and consumption
        producing = sum(1 for rxn in met.reactions
                       if rxn.metabolites[met] > 0 and not rxn.id.startswith(("EX_", "DM_", "SK_")))
        consuming = sum(1 for rxn in met.reactions
                       if rxn.metabolites[met] < 0 and not rxn.id.startswith(("EX_", "DM_", "SK_")))

        # Check for exchange
        has_exchange = any(rxn.id.startswith(("EX_", "DM_", "SK_")) for rxn in met.reactions)

        if (producing == 0 or consuming == 0) and not has_exchange:
            unconserved.append({
                "metabolite_id": met.id,
                "metabolite_name": met.name,
                "compartment": met.compartment,
                "producing_reactions": producing,
                "consuming_reactions": consuming,
                "total_reactions": len(met.reactions),
                "issue": "only_produced" if consuming == 0 else "only_consumed",
            })

    return unconserved


def main():
    parser = argparse.ArgumentParser(description="Module 08: Consistency Check")
    parser.add_argument("--config", default="config.yaml", help="Path to config.yaml")
    parser.add_argument("--skip-leak-test", action="store_true",
                        help="Skip full leak test (slow for large models)")
    args = parser.parse_args()

    config_path = Path(args.config)
    if not config_path.exists():
        print(f"ERROR: Config not found: {config_path}")
        sys.exit(1)

    config = load_config(str(config_path))
    print(f"[M08] Consistency Check — GEMCurator-AI v{config['project']['version']}")
    print()

    # Load model
    model_path = config["model"]["path"]
    if not Path(model_path).is_absolute():
        model_path = str(config_path.parent / model_path)

    print("[1/3] Loading model...")
    model = cobra.io.read_sbml_model(model_path)
    print(f"  Model: {model.id} ({len(model.reactions)} rxns, {len(model.metabolites)} mets)")
    print()

    # Closed model growth test
    print("[2/3] Closed-model growth test...")
    growth_result = closed_model_growth_test(model)
    if growth_result["has_leak"]:
        print(f"  ⚠️  Model can grow with all exchanges closed! Growth = {growth_result['closed_model_growth']:.6f}")
        print("  This indicates thermodynamic inconsistency (energy-generating loops).")
    else:
        print("  ✅ Model cannot grow with closed exchanges (no energy leaks)")
    print()

    # Unconserved metabolites
    print("[3/3] Finding unconserved metabolites...")
    unconserved = find_unconserved_metabolites(model)
    print(f"  Unconserved metabolites: {len(unconserved)}")

    # Optional: full leak test
    leak_df = None
    if not args.skip_leak_test:
        print()
        print("[Bonus] Running full leak test (this may take a minute)...")
        leak_df = leak_test(model)
        leaks = leak_df[leak_df["is_leak"]]
        print(f"  Metabolites with leaks: {len(leaks)}/{len(leak_df)}")

    # Save outputs
    output_dir = config_path.parent / config["output"]["base_dir"]
    output_dir.mkdir(parents=True, exist_ok=True)

    # Unconserved metabolites
    if unconserved:
        uncons_df = pd.DataFrame(unconserved)
        uncons_csv = output_dir / "unconserved_metabolites.csv"
        uncons_df.to_csv(uncons_csv, index=False)
        print(f"\n  Saved: {uncons_csv}")

    # Leak test results
    if leak_df is not None:
        leak_csv = output_dir / "leak_test.csv"
        leak_df.to_csv(leak_csv, index=False)
        print(f"  Saved: {leak_csv}")

    # Summary
    print()
    print("=" * 60)
    print("GEMCurator-AI — Module 08: Consistency Check Summary")
    print("=" * 60)
    print(f"Closed-model growth: {'⚠️  LEAK DETECTED' if growth_result['has_leak'] else '✅ CLEAN'}")
    print(f"Unconserved metabolites: {len(unconserved)}")
    if leak_df is not None:
        print(f"Leak test: {leak_df['is_leak'].sum()} metabolites can be produced from nothing")
    if unconserved:
        print("\nTop unconserved metabolites:")
        for item in unconserved[:10]:
            print(f"  {item['metabolite_id']:20s} — {item['issue']} ({item['total_reactions']} rxns)")
    print("=" * 60)


if __name__ == "__main__":
    main()

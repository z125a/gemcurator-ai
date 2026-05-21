"""
Module 06: Batch Fix Applier
==============================
Apply confirmed fixes to a COPY of the model (never modifies original).

Workflow:
1. Read ai_suggestions.csv
2. Filter to only "confirmed" fixes (fix_confidence == "high" by default)
3. Apply stoichiometric corrections to a model copy
4. Re-validate the fixed model
5. Output fixed model + diff report

Safety:
- NEVER modifies the original model file
- Outputs to a new file: models/iRpa_fixed.xml
- Generates a diff report showing what changed

Input: ai_suggestions.csv + SBML model
Output: output/fixed_model.xml + output/fix_diff_report.csv

Usage:
    python -m modules.m06_batch_fix --config config.yaml --dry-run
    python -m modules.m06_batch_fix --config config.yaml --apply
"""

import argparse
import copy
import sys
from pathlib import Path

import cobra
import pandas as pd
import yaml


def load_config(config_path: str = "config.yaml") -> dict:
    with open(config_path, "r") as f:
        return yaml.safe_load(f)


# Fix recipes: category → function that applies the fix
def fix_add_proton(model: cobra.Model, rxn_id: str) -> dict:
    """Add H+ to balance hydrogen in a reaction."""
    rxn = model.reactions.get_by_id(rxn_id)

    # Calculate H imbalance
    h_balance = 0
    has_formula = True
    for met, coeff in rxn.metabolites.items():
        if not met.formula:
            has_formula = False
            break
        elements = met.elements
        h_balance += coeff * elements.get("H", 0)

    if not has_formula:
        return {"applied": False, "reason": "missing formula"}

    if abs(h_balance) < 1e-6:
        return {"applied": False, "reason": "already balanced for H"}

    # Find or create H+ in cytoplasm
    h_id = "h_c"
    if h_id not in model.metabolites:
        h_met = cobra.Metabolite(h_id, name="H+", formula="H", charge=1, compartment="c")
        model.add_metabolites([h_met])
    else:
        h_met = model.metabolites.get_by_id(h_id)

    # Add H+ to balance (negative h_balance means we need to add H+ as product)
    needed = -h_balance  # if H is -1, we need +1 H+ as product
    rxn.add_metabolites({h_met: needed})

    return {
        "applied": True,
        "action": f"Added {needed:+.0f} H+ ({h_id})",
        "h_imbalance_before": h_balance,
    }


def fix_add_water(model: cobra.Model, rxn_id: str) -> dict:
    """Add H2O to balance H and O simultaneously."""
    rxn = model.reactions.get_by_id(rxn_id)

    h_balance = 0
    o_balance = 0
    has_formula = True
    for met, coeff in rxn.metabolites.items():
        if not met.formula:
            has_formula = False
            break
        elements = met.elements
        h_balance += coeff * elements.get("H", 0)
        o_balance += coeff * elements.get("O", 0)

    if not has_formula:
        return {"applied": False, "reason": "missing formula"}

    # H2O has H:2, O:1. Check if adding water helps.
    # If O imbalance = x and H imbalance = 2x, adding -x H2O fixes both
    if abs(o_balance) < 1e-6:
        return {"applied": False, "reason": "no O imbalance"}

    water_needed = -o_balance  # negative O means add water as product

    # Check if this also fixes H
    h_after = h_balance + water_needed * 2
    if abs(h_after) > abs(h_balance):
        return {"applied": False, "reason": "adding water worsens H balance"}

    # Find or create H2O
    h2o_id = "h2o_c"
    if h2o_id not in model.metabolites:
        h2o_met = cobra.Metabolite(h2o_id, name="Water", formula="H2O", charge=0, compartment="c")
        model.add_metabolites([h2o_met])
    else:
        h2o_met = model.metabolites.get_by_id(h2o_id)

    rxn.add_metabolites({h2o_met: water_needed})

    # If H still imbalanced after water, add H+
    remaining_h = h_balance + water_needed * 2
    action = f"Added {water_needed:+.0f} H2O"

    if abs(remaining_h) > 1e-6:
        h_id = "h_c"
        if h_id not in model.metabolites:
            h_met = cobra.Metabolite(h_id, name="H+", formula="H", charge=1, compartment="c")
            model.add_metabolites([h_met])
        else:
            h_met = model.metabolites.get_by_id(h_id)
        rxn.add_metabolites({h_met: -remaining_h})
        action += f", {-remaining_h:+.0f} H+"

    return {"applied": True, "action": action}


def fix_unblock_reaction(model: cobra.Model, rxn_id: str) -> dict:
    """Try to unblock a reaction by adjusting bounds."""
    rxn = model.reactions.get_by_id(rxn_id)

    if rxn.lower_bound == 0 and rxn.upper_bound == 0:
        # Completely blocked — likely intentional (e.g., glucose in R. palustris)
        return {"applied": False, "reason": "bounds are 0,0 — likely intentional block"}

    return {"applied": False, "reason": "reaction not trivially fixable"}


def apply_fix(model: cobra.Model, row: pd.Series) -> dict:
    """Apply a single fix based on category."""
    rxn_id = row["reaction_id"]
    category = row.get("category", "")

    if rxn_id not in [r.id for r in model.reactions]:
        return {"reaction_id": rxn_id, "applied": False, "reason": "reaction not in model"}

    if category == "stoichiometry":
        # Check if it's an H-only issue
        result = fix_add_proton(model, rxn_id)
    elif category == "missing_metabolite":
        # Try water first, then proton
        result = fix_add_water(model, rxn_id)
        if not result.get("applied"):
            result = fix_add_proton(model, rxn_id)
    elif category == "other":
        result = fix_unblock_reaction(model, rxn_id)
    else:
        result = {"applied": False, "reason": f"no auto-fix for category: {category}"}

    result["reaction_id"] = rxn_id
    result["category"] = category
    return result


def validate_fixed_model(model: cobra.Model) -> dict:
    """Quick validation of the fixed model."""
    sol = model.optimize()
    growth = sol.objective_value if sol.status == "optimal" else 0.0

    # Count mass-balanced reactions
    balanced = 0
    imbalanced = 0
    for rxn in model.reactions:
        if rxn.id.startswith(("EX_", "DM_", "SK_")) or "biomass" in rxn.id.lower():
            continue
        balance = {}
        ok = True
        for met, coeff in rxn.metabolites.items():
            if not met.formula:
                ok = False
                break
            for elem, count in met.elements.items():
                balance[elem] = balance.get(elem, 0) + coeff * count
        if not ok:
            continue
        if all(abs(v) < 1e-6 for v in balance.values()):
            balanced += 1
        else:
            imbalanced += 1

    return {
        "growth_rate": growth,
        "mass_balanced": balanced,
        "mass_imbalanced": imbalanced,
    }


def main():
    parser = argparse.ArgumentParser(description="Module 06: Batch Fix Applier")
    parser.add_argument("--config", default="config.yaml", help="Path to config.yaml")
    parser.add_argument("--dry-run", action="store_true", help="Show what would be fixed without applying")
    parser.add_argument("--apply", action="store_true", help="Actually apply fixes and save model")
    parser.add_argument("--min-confidence", default="high",
                        choices=["high", "medium", "low"],
                        help="Minimum fix confidence to apply")
    args = parser.parse_args()

    if not args.dry_run and not args.apply:
        print("ERROR: Must specify --dry-run or --apply")
        sys.exit(1)

    config_path = Path(args.config)
    config = load_config(str(config_path))
    print(f"[M06] Batch Fix Applier — GEMCurator-AI v{config['project']['version']}")
    print(f"  Mode: {'DRY RUN' if args.dry_run else 'APPLY'}")
    print(f"  Min confidence: {args.min_confidence}")
    print()

    # Load
    model_path = config["model"]["path"]
    if not Path(model_path).is_absolute():
        model_path = str(config_path.parent / model_path)

    suggestions_csv = config_path.parent / config["output"]["ai_suggestions"]
    if not suggestions_csv.exists():
        print(f"ERROR: AI suggestions not found. Run M03 first.")
        sys.exit(1)

    print("[1/4] Loading model and suggestions...")
    original_model = cobra.io.read_sbml_model(model_path)
    suggestions_df = pd.read_csv(suggestions_csv)
    print(f"  Model: {original_model.id}")
    print(f"  Suggestions: {len(suggestions_df)} total")

    # Filter by confidence
    conf_order = {"high": 3, "medium": 2, "low": 1}
    min_level = conf_order[args.min_confidence]
    eligible = suggestions_df[
        suggestions_df["fix_confidence"].map(lambda x: conf_order.get(x, 0) >= min_level)
    ]
    print(f"  Eligible (confidence >= {args.min_confidence}): {len(eligible)}")
    print()

    # Validate original
    print("[2/4] Validating original model...")
    orig_stats = validate_fixed_model(original_model)
    print(f"  Growth rate: {orig_stats['growth_rate']:.4f} h⁻¹")
    print(f"  Mass balanced: {orig_stats['mass_balanced']}, Imbalanced: {orig_stats['mass_imbalanced']}")
    print()

    # Apply fixes to a copy
    print(f"[3/4] {'Simulating' if args.dry_run else 'Applying'} {len(eligible)} fixes...")
    fixed_model = original_model.copy()

    fix_results = []
    applied_count = 0
    for _, row in eligible.iterrows():
        result = apply_fix(fixed_model, row)
        fix_results.append(result)
        if result.get("applied"):
            applied_count += 1
            status = "✅"
        else:
            status = "⏭️ "
        if not args.dry_run or result.get("applied"):
            print(f"  {status} {result['reaction_id']:15s} — {result.get('action', result.get('reason', ''))}")

    print(f"\n  Applied: {applied_count}/{len(eligible)}")
    print()

    # Validate fixed model
    print("[4/4] Validating fixed model...")
    fixed_stats = validate_fixed_model(fixed_model)
    print(f"  Growth rate: {fixed_stats['growth_rate']:.4f} h⁻¹ (was {orig_stats['growth_rate']:.4f})")
    print(f"  Mass balanced: {fixed_stats['mass_balanced']} (was {orig_stats['mass_balanced']})")
    print(f"  Mass imbalanced: {fixed_stats['mass_imbalanced']} (was {orig_stats['mass_imbalanced']})")

    # Check for regression
    growth_change = fixed_stats["growth_rate"] - orig_stats["growth_rate"]
    if fixed_stats["growth_rate"] < 0.001 and orig_stats["growth_rate"] > 0.001:
        print("\n  ⚠️  WARNING: Fixed model cannot grow! Fixes may have broken the model.")
        print("  Consider reverting or applying fixes individually.")

    print()

    # Save outputs
    output_dir = config_path.parent / config["output"]["base_dir"]
    output_dir.mkdir(parents=True, exist_ok=True)

    # Diff report
    diff_df = pd.DataFrame(fix_results)
    diff_csv = output_dir / "fix_diff_report.csv"
    diff_df.to_csv(diff_csv, index=False)
    print(f"  Diff report: {diff_csv}")

    # Save fixed model (only in apply mode)
    if args.apply and applied_count > 0:
        fixed_model_path = output_dir / "iRpa_fixed.xml"
        cobra.io.write_sbml_model(fixed_model, str(fixed_model_path))
        print(f"  Fixed model: {fixed_model_path}")
        print(f"\n  ⚠️  Original model was NOT modified.")
    elif args.dry_run:
        print(f"\n  DRY RUN complete. Use --apply to save the fixed model.")

    # Summary
    print()
    print("=" * 60)
    print("GEMCurator-AI — Module 06: Batch Fix Summary")
    print("=" * 60)
    print(f"Fixes attempted: {len(eligible)}")
    print(f"Fixes applied: {applied_count}")
    print(f"Growth rate change: {growth_change:+.4f} h⁻¹")
    print(f"Mass balance improvement: {orig_stats['mass_imbalanced'] - fixed_stats['mass_imbalanced']:+d} reactions fixed")
    print("=" * 60)


if __name__ == "__main__":
    main()

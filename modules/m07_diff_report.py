"""
Module 07: Diff Report
========================
Compare original vs fixed model and generate a detailed diff report.

Compares:
1. Stoichiometry changes (per reaction)
2. FBA flux distribution changes
3. Model statistics (reactions, metabolites, mass balance)
4. Growth rate and key flux changes

Input: Original model + fixed model (output/iRpa_fixed.xml)
Output: output/diff_report.md + output/diff_details.csv

Usage:
    python -m modules.m07_diff_report --config config.yaml
"""

import argparse
import sys
from pathlib import Path

import cobra
import pandas as pd
import yaml
from cobra.flux_analysis import flux_variability_analysis


def load_config(config_path: str = "config.yaml") -> dict:
    with open(config_path, "r") as f:
        return yaml.safe_load(f)


def get_model_stats(model: cobra.Model) -> dict:
    """Get basic model statistics."""
    sol = model.optimize()
    growth = sol.objective_value if sol.status == "optimal" else 0.0

    # Mass balance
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
        "reactions": len(model.reactions),
        "metabolites": len(model.metabolites),
        "genes": len(model.genes),
        "growth_rate": growth,
        "mass_balanced": balanced,
        "mass_imbalanced": imbalanced,
    }


def compare_stoichiometry(orig_model: cobra.Model, fixed_model: cobra.Model) -> list:
    """Compare stoichiometry of all reactions between two models."""
    diffs = []

    # Get all reaction IDs from both models
    orig_ids = {r.id for r in orig_model.reactions}
    fixed_ids = {r.id for r in fixed_model.reactions}

    # Reactions only in fixed (newly added)
    for rxn_id in fixed_ids - orig_ids:
        rxn = fixed_model.reactions.get_by_id(rxn_id)
        diffs.append({
            "reaction_id": rxn_id,
            "change_type": "ADDED",
            "original": "",
            "fixed": _format_stoich(rxn),
            "metabolites_added": "",
            "metabolites_removed": "",
        })

    # Reactions only in original (removed)
    for rxn_id in orig_ids - fixed_ids:
        rxn = orig_model.reactions.get_by_id(rxn_id)
        diffs.append({
            "reaction_id": rxn_id,
            "change_type": "REMOVED",
            "original": _format_stoich(rxn),
            "fixed": "",
            "metabolites_added": "",
            "metabolites_removed": "",
        })

    # Reactions in both — check for changes
    for rxn_id in orig_ids & fixed_ids:
        orig_rxn = orig_model.reactions.get_by_id(rxn_id)
        fixed_rxn = fixed_model.reactions.get_by_id(rxn_id)

        orig_mets = {m.id: v for m, v in orig_rxn.metabolites.items()}
        fixed_mets = {m.id: v for m, v in fixed_rxn.metabolites.items()}

        if orig_mets != fixed_mets:
            # Find what changed
            added = []
            removed = []
            changed = []

            all_met_ids = set(orig_mets.keys()) | set(fixed_mets.keys())
            for mid in all_met_ids:
                orig_coeff = orig_mets.get(mid, 0)
                fixed_coeff = fixed_mets.get(mid, 0)
                if abs(orig_coeff) < 1e-9 and abs(fixed_coeff) > 1e-9:
                    added.append(f"{mid}({fixed_coeff:+g})")
                elif abs(orig_coeff) > 1e-9 and abs(fixed_coeff) < 1e-9:
                    removed.append(f"{mid}({orig_coeff:+g})")
                elif abs(orig_coeff - fixed_coeff) > 1e-9:
                    changed.append(f"{mid}({orig_coeff:+g}→{fixed_coeff:+g})")

            diffs.append({
                "reaction_id": rxn_id,
                "change_type": "MODIFIED",
                "original": _format_stoich(orig_rxn),
                "fixed": _format_stoich(fixed_rxn),
                "metabolites_added": "; ".join(added),
                "metabolites_removed": "; ".join(removed),
                "metabolites_changed": "; ".join(changed),
            })

    return diffs


def _format_stoich(rxn) -> str:
    """Format reaction stoichiometry compactly."""
    reactants = " + ".join(
        f"{abs(v):g} {m.id}" if abs(v) != 1 else m.id
        for m, v in rxn.metabolites.items() if v < 0
    )
    products = " + ".join(
        f"{v:g} {m.id}" if v != 1 else m.id
        for m, v in rxn.metabolites.items() if v > 0
    )
    arrow = "<=>" if rxn.reversibility else "-->"
    return f"{reactants} {arrow} {products}"


def compare_fluxes(orig_model: cobra.Model, fixed_model: cobra.Model) -> pd.DataFrame:
    """Compare FBA flux solutions between models."""
    orig_sol = orig_model.optimize()
    fixed_sol = fixed_model.optimize()

    if orig_sol.status != "optimal" or fixed_sol.status != "optimal":
        return pd.DataFrame()

    # Get common reactions
    common_ids = set(r.id for r in orig_model.reactions) & set(r.id for r in fixed_model.reactions)

    records = []
    for rxn_id in sorted(common_ids):
        orig_flux = orig_sol.fluxes.get(rxn_id, 0)
        fixed_flux = fixed_sol.fluxes.get(rxn_id, 0)
        diff = fixed_flux - orig_flux

        if abs(diff) > 1e-6:  # Only report significant changes
            records.append({
                "reaction_id": rxn_id,
                "original_flux": round(orig_flux, 6),
                "fixed_flux": round(fixed_flux, 6),
                "flux_change": round(diff, 6),
                "pct_change": round(100 * diff / orig_flux, 1) if abs(orig_flux) > 1e-9 else None,
            })

    return pd.DataFrame(records)


def generate_diff_markdown(orig_stats: dict, fixed_stats: dict,
                           stoich_diffs: list, flux_df: pd.DataFrame) -> str:
    """Generate Markdown diff report."""
    lines = []

    lines.append("# GEMCurator-AI — Model Diff Report")
    lines.append("")
    lines.append("Comparison between original and fixed model after batch curation.")
    lines.append("")

    # Section 1: Overview
    lines.append("## 1. Model Statistics Comparison")
    lines.append("")
    lines.append("| Metric | Original | Fixed | Change |")
    lines.append("|--------|----------|-------|--------|")

    metrics = [
        ("Reactions", "reactions"),
        ("Metabolites", "metabolites"),
        ("Genes", "genes"),
        ("Growth rate (h⁻¹)", "growth_rate"),
        ("Mass balanced", "mass_balanced"),
        ("Mass imbalanced", "mass_imbalanced"),
    ]
    for label, key in metrics:
        orig_val = orig_stats[key]
        fixed_val = fixed_stats[key]
        if isinstance(orig_val, float):
            diff = fixed_val - orig_val
            diff_str = f"{diff:+.4f}" if abs(diff) > 1e-6 else "—"
            lines.append(f"| {label} | {orig_val:.4f} | {fixed_val:.4f} | {diff_str} |")
        else:
            diff = fixed_val - orig_val
            diff_str = f"{diff:+d}" if diff != 0 else "—"
            lines.append(f"| {label} | {orig_val} | {fixed_val} | {diff_str} |")
    lines.append("")

    # Section 2: Stoichiometry Changes
    lines.append("## 2. Stoichiometry Changes")
    lines.append("")
    modified = [d for d in stoich_diffs if d["change_type"] == "MODIFIED"]
    added = [d for d in stoich_diffs if d["change_type"] == "ADDED"]
    removed = [d for d in stoich_diffs if d["change_type"] == "REMOVED"]

    lines.append(f"- **Modified reactions:** {len(modified)}")
    lines.append(f"- **Added reactions:** {len(added)}")
    lines.append(f"- **Removed reactions:** {len(removed)}")
    lines.append("")

    if modified:
        lines.append("### Modified Reactions")
        lines.append("")
        lines.append("| Reaction | Metabolites Added | Metabolites Removed |")
        lines.append("|----------|-------------------|---------------------|")
        for d in modified:
            added_mets = d.get("metabolites_added", "")
            removed_mets = d.get("metabolites_removed", "")
            changed_mets = d.get("metabolites_changed", "")
            detail = added_mets or changed_mets or "—"
            lines.append(f"| `{d['reaction_id']}` | {detail} | {removed_mets or '—'} |")
        lines.append("")

    # Section 3: Flux Changes
    lines.append("## 3. Flux Distribution Changes")
    lines.append("")

    if len(flux_df) > 0:
        lines.append(f"**{len(flux_df)} reactions** show flux changes after fixes.")
        lines.append("")

        # Top flux changes
        top_changes = flux_df.reindex(
            flux_df["flux_change"].abs().sort_values(ascending=False).index
        ).head(15)

        lines.append("### Top Flux Changes")
        lines.append("")
        lines.append("| Reaction | Original | Fixed | Change |")
        lines.append("|----------|----------|-------|--------|")
        for _, row in top_changes.iterrows():
            lines.append(
                f"| `{row['reaction_id']}` | {row['original_flux']:.4f} | "
                f"{row['fixed_flux']:.4f} | {row['flux_change']:+.4f} |"
            )
        lines.append("")
    else:
        lines.append("No significant flux changes detected (model behavior preserved).")
        lines.append("")

    # Section 4: Verdict
    lines.append("## 4. Curation Verdict")
    lines.append("")

    growth_change = fixed_stats["growth_rate"] - orig_stats["growth_rate"]
    balance_improvement = orig_stats["mass_imbalanced"] - fixed_stats["mass_imbalanced"]

    if abs(growth_change) < 0.001 and balance_improvement > 0:
        lines.append("✅ **SAFE TO ACCEPT** — Mass balance improved with no growth rate regression.")
    elif fixed_stats["growth_rate"] < 0.001:
        lines.append("❌ **REJECT** — Fixed model cannot grow. Fixes broke the model.")
    elif abs(growth_change) > 0.01:
        lines.append(f"⚠️ **REVIEW NEEDED** — Growth rate changed by {growth_change:+.4f} h⁻¹.")
    else:
        lines.append("🔵 **NEUTRAL** — No significant improvement or regression.")

    lines.append("")
    lines.append("---")
    lines.append("*Generated by GEMCurator-AI Module 07*")

    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description="Module 07: Diff Report")
    parser.add_argument("--config", default="config.yaml", help="Path to config.yaml")
    args = parser.parse_args()

    config_path = Path(args.config)
    if not config_path.exists():
        print(f"ERROR: Config not found: {config_path}")
        sys.exit(1)

    config = load_config(str(config_path))
    print(f"[M07] Diff Report — GEMCurator-AI v{config['project']['version']}")
    print()

    # Resolve paths
    model_path = config["model"]["path"]
    if not Path(model_path).is_absolute():
        model_path = str(config_path.parent / model_path)

    output_dir = config_path.parent / config["output"]["base_dir"]
    fixed_model_path = output_dir / "iRpa_fixed.xml"

    if not fixed_model_path.exists():
        print(f"ERROR: Fixed model not found: {fixed_model_path}")
        print("  Run M06 with --apply first.")
        sys.exit(1)

    # Load both models
    print("[1/4] Loading models...")
    orig_model = cobra.io.read_sbml_model(model_path)
    fixed_model = cobra.io.read_sbml_model(str(fixed_model_path))
    print(f"  Original: {orig_model.id}")
    print(f"  Fixed: {fixed_model.id}")
    print()

    # Get stats
    print("[2/4] Computing model statistics...")
    orig_stats = get_model_stats(orig_model)
    fixed_stats = get_model_stats(fixed_model)
    print(f"  Original growth: {orig_stats['growth_rate']:.4f} h⁻¹")
    print(f"  Fixed growth: {fixed_stats['growth_rate']:.4f} h⁻¹")
    print()

    # Compare stoichiometry
    print("[3/4] Comparing stoichiometry...")
    stoich_diffs = compare_stoichiometry(orig_model, fixed_model)
    modified = [d for d in stoich_diffs if d["change_type"] == "MODIFIED"]
    print(f"  Modified reactions: {len(modified)}")
    print()

    # Compare fluxes
    print("[4/4] Comparing flux distributions...")
    flux_df = compare_fluxes(orig_model, fixed_model)
    print(f"  Reactions with flux changes: {len(flux_df)}")
    print()

    # Generate report
    report = generate_diff_markdown(orig_stats, fixed_stats, stoich_diffs, flux_df)

    report_path = output_dir / "diff_report.md"
    with open(report_path, "w") as f:
        f.write(report)
    print(f"  Report saved: {report_path}")

    # Save detailed CSV
    if stoich_diffs:
        diff_csv = output_dir / "diff_details.csv"
        pd.DataFrame(stoich_diffs).to_csv(diff_csv, index=False)
        print(f"  Details CSV: {diff_csv}")

    if len(flux_df) > 0:
        flux_csv = output_dir / "flux_changes.csv"
        flux_df.to_csv(flux_csv, index=False)
        print(f"  Flux changes: {flux_csv}")

    # Print verdict
    print()
    growth_change = fixed_stats["growth_rate"] - orig_stats["growth_rate"]
    balance_improvement = orig_stats["mass_imbalanced"] - fixed_stats["mass_imbalanced"]

    print("=" * 60)
    print("VERDICT:")
    if abs(growth_change) < 0.001 and balance_improvement > 0:
        print("  ✅ SAFE TO ACCEPT")
        print(f"     Mass balance: {balance_improvement} reactions fixed")
        print(f"     Growth rate: unchanged ({fixed_stats['growth_rate']:.4f} h⁻¹)")
    elif fixed_stats["growth_rate"] < 0.001:
        print("  ❌ REJECT — model cannot grow after fixes")
    else:
        print(f"  ⚠️  REVIEW — growth changed by {growth_change:+.4f}")
    print("=" * 60)


if __name__ == "__main__":
    main()

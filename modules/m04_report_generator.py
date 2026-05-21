"""
Module 04: Summary Report Generator
=====================================
Generate a human-readable Markdown report combining all module outputs.

Includes:
- Model overview (reactions, metabolites, genes)
- Evidence level distribution
- QA/QC score distribution
- CRITICAL/WARNING reaction table with AI suggestions
- Actionable next steps

Input: evidence_inventory.csv + qaqc_report.csv + ai_suggestions.csv
Output: output/curation_report.md

Usage:
    python -m modules.m04_report_generator --config config.yaml
"""

import argparse
import sys
from datetime import datetime
from pathlib import Path

import pandas as pd
import yaml


def load_config(config_path: str = "config.yaml") -> dict:
    with open(config_path, "r") as f:
        return yaml.safe_load(f)


def generate_report(evidence_df: pd.DataFrame, qaqc_df: pd.DataFrame,
                    suggestions_df: pd.DataFrame, config: dict) -> str:
    """Generate the full Markdown report."""
    lines = []

    # Header
    lines.append(f"# GEMCurator-AI Curation Report")
    lines.append("")
    lines.append(f"**Generated:** {datetime.now().strftime('%Y-%m-%d %H:%M')}")
    lines.append(f"**Model:** {config['model']['path']}")
    lines.append(f"**Tool version:** {config['project']['version']}")
    lines.append("")

    # --- Section 1: Model Overview ---
    lines.append("## 1. Model Overview")
    lines.append("")
    total = len(qaqc_df)
    lines.append(f"| Metric | Value |")
    lines.append(f"|--------|-------|")
    lines.append(f"| Total reactions | {total} |")

    if "gene_count" in qaqc_df.columns:
        has_gpr = (qaqc_df["gene_count"] > 0).sum()
        lines.append(f"| Reactions with GPR | {has_gpr} ({100*has_gpr/total:.1f}%) |")

    if "evidence_level" in qaqc_df.columns:
        for level in ["GENOMIC", "ANNOTATED", "GAP_FILL", "EXCHANGE"]:
            count = (qaqc_df["evidence_level"] == level).sum()
            if count > 0:
                lines.append(f"| Evidence: {level} | {count} ({100*count/total:.1f}%) |")

    lines.append("")

    # --- Section 2: Quality Score Distribution ---
    lines.append("## 2. Quality Assessment")
    lines.append("")

    # Severity breakdown
    lines.append("### Issue Severity")
    lines.append("")
    lines.append("| Severity | Count | % |")
    lines.append("|----------|-------|---|")
    for sev in ["CRITICAL", "WARNING", "INFO", "OK"]:
        count = (qaqc_df["issue_severity"] == sev).sum()
        pct = 100 * count / total
        emoji = {"CRITICAL": "🔴", "WARNING": "🟡", "INFO": "🔵", "OK": "🟢"}.get(sev, "")
        lines.append(f"| {emoji} {sev} | {count} | {pct:.1f}% |")
    lines.append("")

    # Confidence distribution
    lines.append("### Confidence Score Distribution")
    lines.append("")
    if "confidence_score" in qaqc_df.columns:
        mean_conf = qaqc_df["confidence_score"].mean()
        median_conf = qaqc_df["confidence_score"].median()
        lines.append(f"- **Mean:** {mean_conf:.3f}")
        lines.append(f"- **Median:** {median_conf:.3f}")
        lines.append(f"- **Min:** {qaqc_df['confidence_score'].min():.3f}")
        lines.append(f"- **Max:** {qaqc_df['confidence_score'].max():.3f}")
        lines.append("")

        # Histogram as text
        bins = [(0, 0.3, "Low"), (0.3, 0.5, "Medium"), (0.5, 0.7, "High"), (0.7, 1.01, "Very High")]
        lines.append("| Range | Label | Count | Bar |")
        lines.append("|-------|-------|-------|-----|")
        for lo, hi, label in bins:
            count = ((qaqc_df["confidence_score"] >= lo) & (qaqc_df["confidence_score"] < hi)).sum()
            bar = "█" * (count // 2) if count > 0 else ""
            lines.append(f"| {lo:.1f}-{hi:.1f} | {label} | {count} | {bar} |")
        lines.append("")

    # Mass balance
    lines.append("### Mass Balance")
    lines.append("")
    if "mass_balanced" in qaqc_df.columns:
        balanced = qaqc_df["mass_balanced"].sum()
        imbalanced = (qaqc_df["mass_balanced"] == False).sum()
        unknown = qaqc_df["mass_balanced"].isna().sum()
        lines.append(f"- ✅ Balanced: {balanced}")
        lines.append(f"- ❌ Imbalanced: {imbalanced}")
        lines.append(f"- ❓ Unknown (missing formula): {unknown}")
    lines.append("")

    # Blocked reactions
    if "is_blocked" in qaqc_df.columns:
        blocked = qaqc_df["is_blocked"].sum()
        lines.append(f"### Blocked Reactions (zero flux): {blocked}")
        lines.append("")

    # --- Section 3: Critical Issues ---
    lines.append("## 3. Critical Issues Requiring Attention")
    lines.append("")

    critical = qaqc_df[qaqc_df["issue_severity"] == "CRITICAL"].copy()
    if len(critical) > 0:
        lines.append(f"**{len(critical)} reactions** require immediate attention:")
        lines.append("")
        lines.append("| # | Reaction | Issue | Confidence |")
        lines.append("|---|----------|-------|------------|")
        for i, (_, row) in enumerate(critical.head(20).iterrows(), 1):
            imb = row.get("mass_imbalance", "")
            if len(str(imb)) > 30:
                imb = str(imb)[:30] + "..."
            conf = row.get("confidence_score", 0)
            lines.append(f"| {i} | `{row['reaction_id']}` | {imb} | {conf:.2f} |")

        if len(critical) > 20:
            lines.append(f"| ... | *{len(critical) - 20} more* | | |")
        lines.append("")
    else:
        lines.append("✅ No critical issues found!")
        lines.append("")

    # --- Section 4: AI Suggestions ---
    lines.append("## 4. AI-Assisted Curation Suggestions")
    lines.append("")
    lines.append("> ⚠️ **ADVISORY ONLY** — These suggestions require expert verification before applying.")
    lines.append("")

    if len(suggestions_df) > 0:
        # Category summary
        lines.append("### Suggestion Categories")
        lines.append("")
        lines.append("| Category | Count |")
        lines.append("|----------|-------|")
        for cat, count in suggestions_df["category"].value_counts().items():
            lines.append(f"| {cat} | {count} |")
        lines.append("")

        # Top suggestions detail
        lines.append("### Top Suggestions")
        lines.append("")
        for i, (_, row) in enumerate(suggestions_df.head(10).iterrows(), 1):
            severity_emoji = "🔴" if row["issue_severity"] == "CRITICAL" else "🟡"
            lines.append(f"#### {i}. {severity_emoji} `{row['reaction_id']}`")
            lines.append("")
            lines.append(f"- **Cause:** {row['likely_cause']}")
            lines.append(f"- **Suggested fix:** {row['suggested_fix']}")
            lines.append(f"- **Confidence:** {row['fix_confidence']}")
            lines.append(f"- **Evidence source:** {row['evidence_source']}")
            lines.append("")
    else:
        lines.append("No AI suggestions generated. Run M03 first.")
        lines.append("")

    # --- Section 5: Actionable Next Steps ---
    lines.append("## 5. Recommended Next Steps")
    lines.append("")
    lines.append("1. **Fix mass imbalances** — Start with high-confidence H+ and H2O suggestions")
    lines.append("2. **Resolve blocked reactions** — Check network connectivity for blocked reactions with GPR")
    lines.append("3. **Add GPR annotations** — Prioritize GAP_FILL reactions in central metabolism")
    lines.append("4. **Cross-reference databases** — Validate stoichiometry against KEGG/MetaCyc")
    lines.append("5. **Re-run validation** — After fixes, re-run M01→M02→M03 pipeline")
    lines.append("")

    # --- Footer ---
    lines.append("---")
    lines.append("")
    lines.append("*Generated by GEMCurator-AI. AI suggestions are advisory only and must be verified by domain experts.*")

    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description="Module 04: Report Generator")
    parser.add_argument("--config", default="config.yaml", help="Path to config.yaml")
    args = parser.parse_args()

    config_path = Path(args.config)
    if not config_path.exists():
        print(f"ERROR: Config not found: {config_path}")
        sys.exit(1)

    config = load_config(str(config_path))
    print(f"[M04] Report Generator — GEMCurator-AI v{config['project']['version']}")
    print()

    # Load all CSVs
    output_dir = config_path.parent / config["output"]["base_dir"]

    evidence_csv = config_path.parent / config["output"]["evidence_table"]
    qaqc_csv = config_path.parent / config["output"]["qaqc_report"]
    suggestions_csv = config_path.parent / config["output"]["ai_suggestions"]

    print("[1/2] Loading module outputs...")

    if not evidence_csv.exists():
        print(f"  ERROR: {evidence_csv} not found. Run M01 first.")
        sys.exit(1)
    evidence_df = pd.read_csv(evidence_csv)
    print(f"  Evidence inventory: {len(evidence_df)} rows")

    if not qaqc_csv.exists():
        print(f"  ERROR: {qaqc_csv} not found. Run M02 first.")
        sys.exit(1)
    qaqc_df = pd.read_csv(qaqc_csv)
    print(f"  QA/QC report: {len(qaqc_df)} rows")

    if suggestions_csv.exists():
        suggestions_df = pd.read_csv(suggestions_csv)
        print(f"  AI suggestions: {len(suggestions_df)} rows")
    else:
        print(f"  AI suggestions: not found (skipping)")
        suggestions_df = pd.DataFrame()

    print()

    # Generate report
    print("[2/2] Generating report...")
    report = generate_report(evidence_df, qaqc_df, suggestions_df, config)

    report_path = output_dir / "curation_report.md"
    report_path.parent.mkdir(parents=True, exist_ok=True)
    with open(report_path, "w") as f:
        f.write(report)

    print(f"  Saved: {report_path}")
    print(f"  Report length: {len(report)} chars, {report.count(chr(10))} lines")
    print()
    print("Done! Open the report:")
    print(f"  cat {report_path}")


if __name__ == "__main__":
    main()

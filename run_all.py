"""
GEMCurator-AI — Run All Modules
=================================
One-command pipeline: M01 → M02 → M03 → M04

Usage:
    python run_all.py
    python run_all.py --config config.yaml --mock
"""

import argparse
import subprocess
import sys
from pathlib import Path


def run_module(module_name: str, args: list) -> bool:
    """Run a module and return success status."""
    cmd = [sys.executable, "-m", module_name] + args
    print(f"\n{'='*60}")
    print(f"  Running: {' '.join(cmd)}")
    print(f"{'='*60}\n")

    result = subprocess.run(cmd, cwd=str(Path(__file__).parent))
    return result.returncode == 0


def main():
    parser = argparse.ArgumentParser(description="GEMCurator-AI: Run All Modules")
    parser.add_argument("--config", default="config.yaml", help="Path to config.yaml")
    parser.add_argument("--mock", action="store_true", help="Use mock AI in M03")
    args = parser.parse_args()

    config_arg = ["--config", args.config]

    print("╔══════════════════════════════════════════════════════════╗")
    print("║          GEMCurator-AI — Full Pipeline Run              ║")
    print("╚══════════════════════════════════════════════════════════╝")

    # M01: Evidence Extractor
    if not run_module("modules.m01_evidence_extractor", config_arg):
        print("\n❌ M01 failed. Aborting.")
        sys.exit(1)

    # M02: QA/QC Scoring
    if not run_module("modules.m02_qaqc_scoring", config_arg):
        print("\n❌ M02 failed. Aborting.")
        sys.exit(1)

    # M03: AI Review
    m03_args = config_arg + (["--mock"] if args.mock else [])
    if not run_module("modules.m03_ai_review", m03_args):
        print("\n❌ M03 failed. Aborting.")
        sys.exit(1)

    # M04: Report Generator
    if not run_module("modules.m04_report_generator", config_arg):
        print("\n❌ M04 failed. Aborting.")
        sys.exit(1)

    # M05: DB Cross-Reference
    if not run_module("modules.m05_db_crossref", config_arg + ["--offline"]):
        print("\n❌ M05 failed. Aborting.")
        sys.exit(1)

    # M06: Batch Fix
    if not run_module("modules.m06_batch_fix", config_arg + ["--apply"]):
        print("\n❌ M06 failed. Aborting.")
        sys.exit(1)

    # M07: Diff Report
    if not run_module("modules.m07_diff_report", config_arg):
        print("\n❌ M07 failed. Aborting.")
        sys.exit(1)

    print("\n╔══════════════════════════════════════════════════════════╗")
    print("║          ✅ All modules completed successfully!          ║")
    print("╚══════════════════════════════════════════════════════════╝")
    print()
    print("Output files:")
    print("  output/evidence_inventory.csv  — M01 evidence table")
    print("  output/qaqc_report.csv         — M02 quality scores")
    print("  output/ai_suggestions.csv      — M03 AI suggestions")
    print("  output/curation_report.md      — M04 final report")
    print("  output/db_crossref.csv         — M05 KEGG cross-reference")
    print("  output/iRpa_fixed.xml          — M06 fixed model")
    print("  output/diff_report.md          — M07 diff report")


if __name__ == "__main__":
    main()

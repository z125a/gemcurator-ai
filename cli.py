#!/usr/bin/env python
"""
GEMCurator-AI — Unified CLI
==============================

Usage:
    gemcurator extract   [--config config.yaml]
    gemcurator qaqc      [--config config.yaml]
    gemcurator review    [--config config.yaml] [--mock]
    gemcurator report    [--config config.yaml]
    gemcurator crossref  [--config config.yaml] [--offline]
    gemcurator fix       [--config config.yaml] [--dry-run|--apply]
    gemcurator diff      [--config config.yaml]
    gemcurator run-all   [--config config.yaml] [--mock]
    gemcurator test
    gemcurator info      [--config config.yaml]
"""

import argparse
import subprocess
import sys
from pathlib import Path


def get_project_root() -> Path:
    """Get the project root (where cli.py lives)."""
    return Path(__file__).parent


def run_module(module_args: list, cwd: Path = None) -> int:
    """Run a module as subprocess."""
    cmd = [sys.executable] + module_args
    result = subprocess.run(cmd, cwd=str(cwd or get_project_root()))
    return result.returncode


def cmd_extract(args):
    """M01: Extract evidence inventory from model."""
    return run_module(["-m", "modules.m01_evidence_extractor", "--config", args.config])


def cmd_qaqc(args):
    """M02: Run QA/QC scoring."""
    return run_module(["-m", "modules.m02_qaqc_scoring", "--config", args.config])


def cmd_review(args):
    """M03: AI advisory review."""
    cmd = ["-m", "modules.m03_ai_review", "--config", args.config]
    if args.mock:
        cmd.append("--mock")
    if args.max_reactions:
        cmd.extend(["--max-reactions", str(args.max_reactions)])
    return run_module(cmd)


def cmd_report(args):
    """M04: Generate summary report."""
    return run_module(["-m", "modules.m04_report_generator", "--config", args.config])


def cmd_crossref(args):
    """M05: Database cross-reference."""
    cmd = ["-m", "modules.m05_db_crossref", "--config", args.config]
    if args.offline:
        cmd.append("--offline")
    return run_module(cmd)


def cmd_fix(args):
    """M06: Batch fix applier."""
    cmd = ["-m", "modules.m06_batch_fix", "--config", args.config]
    if args.dry_run:
        cmd.append("--dry-run")
    else:
        cmd.append("--apply")
    if args.min_confidence:
        cmd.extend(["--min-confidence", args.min_confidence])
    return run_module(cmd)


def cmd_diff(args):
    """M07: Diff report."""
    return run_module(["-m", "modules.m07_diff_report", "--config", args.config])


def cmd_consistency(args):
    """M08: Stoichiometric consistency check."""
    cmd = ["-m", "modules.m08_consistency_check", "--config", args.config]
    if args.skip_leak_test:
        cmd.append("--skip-leak-test")
    return run_module(cmd)


def cmd_run_all(args):
    """Run full pipeline M01→M07."""
    cmd = [str(get_project_root() / "run_all.py")]
    if args.mock:
        cmd.append("--mock")
    cmd.extend(["--config", args.config])
    return run_module(cmd)


def cmd_test(args):
    """Run unit tests."""
    return run_module(["-m", "pytest", "tests/", "-v"])


def cmd_info(args):
    """Show project info and config summary."""
    import yaml

    config_path = get_project_root() / args.config
    if not config_path.exists():
        print(f"Config not found: {config_path}")
        return 1

    with open(config_path) as f:
        config = yaml.safe_load(f)

    print("╔══════════════════════════════════════════════════════════╗")
    print("║              GEMCurator-AI                              ║")
    print("╚══════════════════════════════════════════════════════════╝")
    print(f"  Version:  {config['project']['version']}")
    print(f"  Model:    {config['model']['path']}")
    print(f"  Output:   {config['output']['base_dir']}/")
    print()
    print("  Modules:")
    print("    extract  — M01 Evidence Extractor")
    print("    qaqc     — M02 QA/QC Scoring")
    print("    review   — M03 AI Advisory Review")
    print("    report   — M04 Report Generator")
    print("    crossref — M05 DB Cross-Reference")
    print("    fix      — M06 Batch Fix Applier")
    print("    diff     — M07 Diff Report")
    print()
    print("  Quick start:")
    print("    gemcurator run-all --mock")
    print()

    # Check output status
    output_dir = get_project_root() / config["output"]["base_dir"]
    if output_dir.exists():
        files = list(output_dir.glob("*"))
        print(f"  Output files: {len(files)}")
        for f in sorted(files)[:10]:
            size = f.stat().st_size
            print(f"    {f.name:30s} ({size:,} bytes)")
    else:
        print("  Output: (not yet generated)")

    return 0


def main():
    parser = argparse.ArgumentParser(
        prog="gemcurator",
        description="GEMCurator-AI: Reaction-level evidence audit and AI-assisted curation",
    )
    parser.add_argument("--config", default="config.yaml", help="Path to config.yaml")
    subparsers = parser.add_subparsers(dest="command", help="Available commands")

    # extract
    sub = subparsers.add_parser("extract", help="M01: Extract evidence inventory")
    sub.set_defaults(func=cmd_extract)

    # qaqc
    sub = subparsers.add_parser("qaqc", help="M02: QA/QC scoring")
    sub.set_defaults(func=cmd_qaqc)

    # review
    sub = subparsers.add_parser("review", help="M03: AI advisory review")
    sub.add_argument("--mock", action="store_true", help="Use mock AI (rule-based)")
    sub.add_argument("--max-reactions", type=int, help="Max reactions to review")
    sub.set_defaults(func=cmd_review)

    # report
    sub = subparsers.add_parser("report", help="M04: Generate summary report")
    sub.set_defaults(func=cmd_report)

    # crossref
    sub = subparsers.add_parser("crossref", help="M05: Database cross-reference")
    sub.add_argument("--offline", action="store_true", help="Offline mode (no API)")
    sub.set_defaults(func=cmd_crossref)

    # fix
    sub = subparsers.add_parser("fix", help="M06: Batch fix applier")
    sub.add_argument("--dry-run", action="store_true", help="Preview fixes without applying")
    sub.add_argument("--min-confidence", choices=["high", "medium", "low"], help="Min confidence")
    sub.set_defaults(func=cmd_fix)

    # diff
    sub = subparsers.add_parser("diff", help="M07: Diff report")
    sub.set_defaults(func=cmd_diff)

    # consistency
    sub = subparsers.add_parser("consistency", help="M08: Stoichiometric consistency check")
    sub.add_argument("--skip-leak-test", action="store_true", help="Skip slow leak test")
    sub.set_defaults(func=cmd_consistency)

    # run-all
    sub = subparsers.add_parser("run-all", help="Run full pipeline")
    sub.add_argument("--mock", action="store_true", help="Use mock AI")
    sub.set_defaults(func=cmd_run_all)

    # test
    sub = subparsers.add_parser("test", help="Run unit tests")
    sub.set_defaults(func=cmd_test)

    # info
    sub = subparsers.add_parser("info", help="Show project info")
    sub.set_defaults(func=cmd_info)

    args = parser.parse_args()

    if not args.command:
        parser.print_help()
        return 0

    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())

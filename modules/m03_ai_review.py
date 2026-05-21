"""
Module 03: AI Advisory Review
==============================
For CRITICAL/WARNING reactions, generate AI-assisted curation suggestions.

Design principles:
- AI is ADVISORY ONLY — never auto-modifies the model
- Output is a suggestions table for human review
- Works offline with mock mode (no API key needed for testing)
- Supports OpenAI / Anthropic / local LLM backends

Input: qaqc_report.csv (from M02) + SBML model
Output: ai_suggestions.csv

Usage:
    python -m modules.m03_ai_review --config config.yaml
    python -m modules.m03_ai_review --config config.yaml --mock   # offline test mode
"""

import argparse
import json
import sys
from pathlib import Path

import cobra
import pandas as pd
import yaml
from tqdm import tqdm


def load_config(config_path: str = "config.yaml") -> dict:
    with open(config_path, "r") as f:
        return yaml.safe_load(f)


def load_model(model_path: str) -> cobra.Model:
    return cobra.io.read_sbml_model(model_path)


def build_reaction_context(model: cobra.Model, row: pd.Series) -> dict:
    """Build structured context for a single reaction to send to LLM."""
    rxn = model.reactions.get_by_id(row["reaction_id"])

    # Metabolite details
    metabolites = []
    for met, coeff in rxn.metabolites.items():
        metabolites.append({
            "id": met.id,
            "name": met.name,
            "formula": met.formula or "unknown",
            "charge": met.charge,
            "compartment": met.compartment,
            "coefficient": coeff,
        })

    context = {
        "reaction_id": rxn.id,
        "reaction_name": rxn.name or "",
        "stoichiometry": row.get("stoichiometry", ""),
        "gpr_rule": row.get("gpr_rule", ""),
        "gene_count": int(row.get("gene_count", 0)),
        "evidence_level": row.get("evidence_level", ""),
        "mass_balanced": row.get("mass_balanced"),
        "mass_imbalance": row.get("mass_imbalance", ""),
        "charge_balanced": row.get("charge_balanced"),
        "is_blocked": bool(row.get("is_blocked", False)),
        "confidence_score": float(row.get("confidence_score", 0)),
        "issue_severity": row.get("issue_severity", ""),
        "metabolites": metabolites,
        "lower_bound": rxn.lower_bound,
        "upper_bound": rxn.upper_bound,
    }
    return context


def build_prompt(reaction_context: dict) -> str:
    """Build the LLM prompt for a single reaction review."""
    prompt = f"""You are a metabolic model curation expert. Review the following reaction from a genome-scale metabolic model (GEM) and provide curation suggestions.

## Reaction Details

- **ID**: {reaction_context['reaction_id']}
- **Name**: {reaction_context['reaction_name']}
- **Stoichiometry**: {reaction_context['stoichiometry']}
- **GPR Rule**: {reaction_context['gpr_rule'] or 'NONE'}
- **Evidence Level**: {reaction_context['evidence_level']}
- **Issue Severity**: {reaction_context['issue_severity']}

## Quality Issues

- Mass balanced: {reaction_context['mass_balanced']}
- Mass imbalance: {reaction_context['mass_imbalance']}
- Charge balanced: {reaction_context['charge_balanced']}
- Blocked (zero flux): {reaction_context['is_blocked']}
- Confidence score: {reaction_context['confidence_score']}

## Metabolites Involved

"""
    for met in reaction_context['metabolites']:
        role = "reactant" if met['coefficient'] < 0 else "product"
        prompt += f"- {met['id']} ({met['name']}): formula={met['formula']}, charge={met['charge']}, coeff={met['coefficient']}, role={role}\n"

    prompt += """
## Task

Analyze this reaction and provide:
1. **Likely cause** of the quality issue (1-2 sentences)
2. **Suggested fix** — specific stoichiometric correction or annotation to add
3. **Confidence** in your suggestion (high/medium/low)
4. **Evidence source** — what database or literature would confirm this fix

Respond in JSON format:
{
  "likely_cause": "...",
  "suggested_fix": "...",
  "fix_confidence": "high|medium|low",
  "evidence_source": "...",
  "category": "stoichiometry|missing_metabolite|wrong_compartment|bounds|gpr|other"
}
"""
    return prompt


def mock_ai_review(reaction_context: dict) -> dict:
    """
    Mock AI review for offline testing.
    Generates rule-based suggestions without calling any API.
    """
    rxn_id = reaction_context["reaction_id"]
    issues = []

    # Rule-based analysis
    if reaction_context["mass_balanced"] is False:
        imbalance = reaction_context.get("mass_imbalance", "")

        # Common patterns
        if "H:" in imbalance and "O:" not in imbalance:
            cause = "Missing proton (H+) in reaction — common in simplified amino acid synthesis reactions"
            fix = f"Add H+ (h_c) to balance hydrogen atoms in {rxn_id}"
            category = "stoichiometry"
            confidence = "high"
        elif "H:" in imbalance and "O:" in imbalance:
            cause = "Missing water (H2O) molecule — dehydration/hydration step omitted"
            fix = f"Add H2O (h2o_c) to balance H and O in {rxn_id}"
            category = "missing_metabolite"
            confidence = "high"
        elif "C:" in imbalance:
            cause = "Carbon imbalance suggests a missing CO2 release or carbon-containing cofactor"
            fix = f"Check if CO2 (co2_c) or a C1 carrier is missing from {rxn_id}"
            category = "missing_metabolite"
            confidence = "medium"
        elif "P:" in imbalance:
            cause = "Phosphate imbalance — likely missing Pi or PPi release"
            fix = f"Add inorganic phosphate (pi_c) to products of {rxn_id}"
            category = "missing_metabolite"
            confidence = "medium"
        elif "N:" in imbalance:
            cause = "Nitrogen imbalance — possible missing NH4+ or amino group transfer"
            fix = f"Check nitrogen source/sink in {rxn_id}, likely missing nh4_c or glu_c"
            category = "stoichiometry"
            confidence = "medium"
        else:
            cause = f"Element imbalance ({imbalance}) — reaction may be a lumped/simplified version"
            fix = f"Decompose {rxn_id} into elementary steps or add balancing metabolites"
            category = "stoichiometry"
            confidence = "low"

        return {
            "likely_cause": cause,
            "suggested_fix": fix,
            "fix_confidence": confidence,
            "evidence_source": "KEGG reaction database, MetaCyc",
            "category": category,
        }

    if reaction_context["is_blocked"]:
        if reaction_context["gene_count"] == 0:
            return {
                "likely_cause": "Blocked reaction with no gene evidence — likely an incorrect gap-fill",
                "suggested_fix": f"Verify {rxn_id} is needed; if not, consider removing or adding proper transport/exchange",
                "fix_confidence": "medium",
                "evidence_source": "FVA analysis, pathway databases",
                "category": "other",
            }
        else:
            return {
                "likely_cause": "Reaction has gene evidence but cannot carry flux — upstream/downstream connectivity issue",
                "suggested_fix": f"Check if metabolites in {rxn_id} are connected to the rest of the network; may need transport reactions",
                "fix_confidence": "medium",
                "evidence_source": "Network topology analysis",
                "category": "missing_metabolite",
            }

    # Default for other issues
    return {
        "likely_cause": "Low confidence reaction without specific quality issue identified",
        "suggested_fix": f"Add GPR annotation and external DB cross-references to {rxn_id}",
        "fix_confidence": "low",
        "evidence_source": "KEGG, BiGG, MetaCyc genome annotation",
        "category": "gpr",
    }


def call_llm_api(prompt: str, config: dict) -> dict:
    """
    Call LLM API for real AI review.
    Currently a placeholder — returns error if no API key configured.
    """
    ai_config = config.get("modules", {}).get("ai_review", {})
    provider = ai_config.get("provider", "openai")

    # Check for API key in environment
    import os
    if provider == "openai":
        api_key = os.environ.get("OPENAI_API_KEY")
        if not api_key:
            raise RuntimeError("OPENAI_API_KEY not set. Use --mock for offline testing.")

        import openai
        client = openai.OpenAI(api_key=api_key)
        response = client.chat.completions.create(
            model=ai_config.get("model", "gpt-4o"),
            messages=[{"role": "user", "content": prompt}],
            temperature=ai_config.get("temperature", 0.2),
            response_format={"type": "json_object"},
        )
        return json.loads(response.choices[0].message.content)

    elif provider == "anthropic":
        api_key = os.environ.get("ANTHROPIC_API_KEY")
        if not api_key:
            raise RuntimeError("ANTHROPIC_API_KEY not set. Use --mock for offline testing.")

        import anthropic
        client = anthropic.Anthropic(api_key=api_key)
        response = client.messages.create(
            model=ai_config.get("model", "claude-sonnet-4-20250514"),
            max_tokens=1024,
            messages=[{"role": "user", "content": prompt}],
        )
        return json.loads(response.content[0].text)

    else:
        raise RuntimeError(f"Unsupported AI provider: {provider}")


def main():
    parser = argparse.ArgumentParser(description="Module 03: AI Advisory Review")
    parser.add_argument("--config", default="config.yaml", help="Path to config.yaml")
    parser.add_argument("--mock", action="store_true", help="Use mock AI (rule-based, no API needed)")
    parser.add_argument("--max-reactions", type=int, default=None, help="Max reactions to review")
    args = parser.parse_args()

    config_path = Path(args.config)
    if not config_path.exists():
        print(f"ERROR: Config not found: {config_path}")
        sys.exit(1)

    config = load_config(str(config_path))
    print(f"[M03] AI Advisory Review — GEMCurator-AI v{config['project']['version']}")
    print(f"  Mode: {'MOCK (rule-based)' if args.mock else 'LIVE API'}")
    print()

    # Resolve paths
    model_path = config["model"]["path"]
    if not Path(model_path).is_absolute():
        model_path = str(config_path.parent / model_path)

    qaqc_csv = config_path.parent / config["output"]["qaqc_report"]
    if not qaqc_csv.exists():
        print(f"ERROR: QA/QC report not found: {qaqc_csv}")
        print("  Run M02 first: python -m modules.m02_qaqc_scoring --config config.yaml")
        sys.exit(1)

    # Load
    print("[1/3] Loading model and QA/QC report...")
    model = load_model(model_path)
    df = pd.read_csv(qaqc_csv)
    print(f"  Model: {model.id}")
    print(f"  QA/QC report: {len(df)} reactions")
    print()

    # Filter reactions needing review
    review_targets = df[df["issue_severity"].isin(["CRITICAL", "WARNING"])].copy()
    ai_config = config.get("modules", {}).get("ai_review", {})
    max_rxns = args.max_reactions or ai_config.get("max_reactions_per_batch", 50)
    review_targets = review_targets.head(max_rxns)

    print(f"[2/3] Reviewing {len(review_targets)} reactions (CRITICAL + WARNING)...")
    print()

    # Generate suggestions
    suggestions = []
    for idx, (_, row) in enumerate(tqdm(review_targets.iterrows(), total=len(review_targets), desc="  Reviewing")):
        rxn_id = row["reaction_id"]
        context = build_reaction_context(model, row)

        if args.mock:
            result = mock_ai_review(context)
        else:
            try:
                prompt = build_prompt(context)
                result = call_llm_api(prompt, config)
            except RuntimeError as e:
                print(f"  ERROR: {e}")
                print("  Falling back to mock mode.")
                result = mock_ai_review(context)

        suggestions.append({
            "reaction_id": rxn_id,
            "issue_severity": row["issue_severity"],
            "confidence_score": row["confidence_score"],
            "likely_cause": result.get("likely_cause", ""),
            "suggested_fix": result.get("suggested_fix", ""),
            "fix_confidence": result.get("fix_confidence", ""),
            "evidence_source": result.get("evidence_source", ""),
            "category": result.get("category", ""),
        })

    print(f"  Reviewed {len(suggestions)} reactions total")
    print()

    # Save output
    print("[3/3] Saving suggestions...")
    output_dir = config_path.parent / config["output"]["base_dir"]
    output_dir.mkdir(parents=True, exist_ok=True)

    suggestions_df = pd.DataFrame(suggestions)
    output_csv = config_path.parent / config["output"]["ai_suggestions"]
    suggestions_df.to_csv(output_csv, index=False)
    print(f"  Saved: {output_csv}")

    # Summary
    print()
    print("=" * 60)
    print("GEMCurator-AI — Module 03: AI Review Summary")
    print("=" * 60)
    print(f"Reactions reviewed: {len(suggestions_df)}")
    print()
    print("Fix categories:")
    for cat, count in suggestions_df["category"].value_counts().items():
        print(f"  {cat:20s}: {count}")
    print()
    print("Fix confidence:")
    for conf, count in suggestions_df["fix_confidence"].value_counts().items():
        print(f"  {conf:10s}: {count}")
    print()
    print("Top 5 suggestions:")
    for _, row in suggestions_df.head(5).iterrows():
        print(f"  [{row['issue_severity']}] {row['reaction_id']}")
        print(f"    Cause: {row['likely_cause'][:80]}")
        print(f"    Fix:   {row['suggested_fix'][:80]}")
        print()
    print("=" * 60)
    print()
    print("⚠️  ADVISORY ONLY — These are suggestions for human review.")
    print("    Do NOT auto-apply without expert verification.")

    # Save summary
    summary_path = output_dir / "m03_summary.txt"
    with open(summary_path, "w") as f:
        f.write(f"AI Review Summary (mode: {'mock' if args.mock else 'live'})\n")
        f.write(f"Reactions reviewed: {len(suggestions_df)}\n")
        f.write(f"Categories: {dict(suggestions_df['category'].value_counts())}\n")
        f.write(f"Confidence: {dict(suggestions_df['fix_confidence'].value_counts())}\n")
    print(f"\n  Summary saved: {summary_path}")


if __name__ == "__main__":
    main()

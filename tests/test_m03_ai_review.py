"""Unit tests for Module 03: AI Advisory Review."""

import pandas as pd
import pytest

from modules.m03_ai_review import (
    build_prompt,
    build_reaction_context,
    mock_ai_review,
)


class TestBuildReactionContext:
    def test_context_has_required_fields(self, mini_model):
        row = pd.Series({
            "reaction_id": "RXN_BALANCED",
            "stoichiometry": "a_c --> b_c + h_c",
            "gpr_rule": "gene_A",
            "gene_count": 1,
            "evidence_level": "GENOMIC",
            "mass_balanced": True,
            "mass_imbalance": "",
            "charge_balanced": True,
            "is_blocked": False,
            "confidence_score": 0.9,
            "issue_severity": "OK",
        })
        ctx = build_reaction_context(mini_model, row)
        assert ctx["reaction_id"] == "RXN_BALANCED"
        assert ctx["gene_count"] == 1
        assert len(ctx["metabolites"]) > 0

    def test_metabolites_have_formula(self, mini_model):
        row = pd.Series({
            "reaction_id": "RXN_BALANCED",
            "stoichiometry": "",
            "gpr_rule": "gene_A",
            "gene_count": 1,
            "evidence_level": "GENOMIC",
            "mass_balanced": True,
            "mass_imbalance": "",
            "charge_balanced": True,
            "is_blocked": False,
            "confidence_score": 0.9,
            "issue_severity": "OK",
        })
        ctx = build_reaction_context(mini_model, row)
        for met in ctx["metabolites"]:
            assert "formula" in met
            assert "coefficient" in met


class TestBuildPrompt:
    def test_prompt_contains_reaction_id(self):
        ctx = {
            "reaction_id": "TEST_RXN",
            "reaction_name": "Test",
            "stoichiometry": "A -> B",
            "gpr_rule": "",
            "evidence_level": "GAP_FILL",
            "issue_severity": "CRITICAL",
            "mass_balanced": False,
            "mass_imbalance": "H:-1",
            "charge_balanced": True,
            "is_blocked": False,
            "confidence_score": 0.3,
            "metabolites": [{"id": "a_c", "name": "A", "formula": "CH4", "charge": 0, "coefficient": -1}],
        }
        prompt = build_prompt(ctx)
        assert "TEST_RXN" in prompt
        assert "CRITICAL" in prompt
        assert "H:-1" in prompt


class TestMockAiReview:
    def test_h_imbalance_suggests_proton(self):
        ctx = {
            "reaction_id": "RXN1",
            "mass_balanced": False,
            "mass_imbalance": "H:-1.0",
            "is_blocked": False,
            "gene_count": 0,
        }
        result = mock_ai_review(ctx)
        assert result["category"] == "stoichiometry"
        assert result["fix_confidence"] == "high"
        assert "H+" in result["suggested_fix"] or "h_c" in result["suggested_fix"]

    def test_h_and_o_imbalance_suggests_water(self):
        ctx = {
            "reaction_id": "RXN2",
            "mass_balanced": False,
            "mass_imbalance": "H:+2.0, O:+1.0",
            "is_blocked": False,
            "gene_count": 0,
        }
        result = mock_ai_review(ctx)
        assert result["category"] == "missing_metabolite"
        assert "H2O" in result["suggested_fix"] or "h2o" in result["suggested_fix"]

    def test_blocked_no_gpr_suggests_removal(self):
        ctx = {
            "reaction_id": "RXN3",
            "mass_balanced": True,
            "mass_imbalance": "",
            "is_blocked": True,
            "gene_count": 0,
        }
        result = mock_ai_review(ctx)
        assert result["category"] == "other"
        assert "gap-fill" in result["likely_cause"].lower()

    def test_blocked_with_gpr_suggests_connectivity(self):
        ctx = {
            "reaction_id": "RXN4",
            "mass_balanced": True,
            "mass_imbalance": "",
            "is_blocked": True,
            "gene_count": 2,
        }
        result = mock_ai_review(ctx)
        assert "connectivity" in result["likely_cause"].lower() or "transport" in result["suggested_fix"].lower()

    def test_carbon_imbalance(self):
        ctx = {
            "reaction_id": "RXN5",
            "mass_balanced": False,
            "mass_imbalance": "C:-1.0",
            "is_blocked": False,
            "gene_count": 0,
        }
        result = mock_ai_review(ctx)
        assert result["fix_confidence"] == "medium"
        assert "CO2" in result["suggested_fix"] or "carbon" in result["likely_cause"].lower()

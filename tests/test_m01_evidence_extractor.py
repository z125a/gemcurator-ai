"""Unit tests for Module 01: Evidence Extractor."""

import pandas as pd
import pytest

from modules.m01_evidence_extractor import (
    classify_evidence_level,
    extract_evidence_inventory,
    extract_miriam_annotations,
    extract_stoichiometry,
)


class TestClassifyEvidenceLevel:
    def test_exchange_reaction(self, mini_model):
        rxn = mini_model.reactions.get_by_id("EX_a_e")
        assert classify_evidence_level(rxn) == "EXCHANGE"

    def test_genomic_with_gpr(self, mini_model):
        rxn = mini_model.reactions.get_by_id("RXN_BALANCED")
        assert classify_evidence_level(rxn) == "GENOMIC"

    def test_gap_fill_no_gpr_no_annotation(self, mini_model):
        rxn = mini_model.reactions.get_by_id("RXN_IMBALANCED")
        assert classify_evidence_level(rxn) == "GAP_FILL"


class TestExtractStoichiometry:
    def test_irreversible_reaction(self, mini_model):
        rxn = mini_model.reactions.get_by_id("RXN_BALANCED")
        stoich = extract_stoichiometry(rxn)
        assert "-->" in stoich
        assert "a_c" in stoich
        assert "b_c" in stoich

    def test_exchange_reaction(self, mini_model):
        rxn = mini_model.reactions.get_by_id("EX_a_e")
        stoich = extract_stoichiometry(rxn)
        assert "a_e" in stoich


class TestExtractEvidenceInventory:
    def test_returns_dataframe(self, mini_model, config):
        df = extract_evidence_inventory(mini_model, config)
        assert isinstance(df, pd.DataFrame)
        assert len(df) == 4  # 3 internal + 1 exchange

    def test_has_required_columns(self, mini_model, config):
        df = extract_evidence_inventory(mini_model, config)
        required = ["reaction_id", "reaction_name", "stoichiometry",
                    "gpr_rule", "gene_count", "evidence_level"]
        for col in required:
            assert col in df.columns, f"Missing column: {col}"

    def test_gpr_extraction(self, mini_model, config):
        df = extract_evidence_inventory(mini_model, config)
        balanced_row = df[df["reaction_id"] == "RXN_BALANCED"].iloc[0]
        assert balanced_row["gpr_rule"] == "gene_A"
        assert balanced_row["gene_count"] == 1

    def test_evidence_levels_correct(self, mini_model, config):
        df = extract_evidence_inventory(mini_model, config)
        levels = dict(zip(df["reaction_id"], df["evidence_level"]))
        assert levels["RXN_BALANCED"] == "GENOMIC"
        assert levels["RXN_IMBALANCED"] == "GAP_FILL"
        assert levels["EX_a_e"] == "EXCHANGE"


class TestWithRealModel:
    def test_real_model_extraction(self, real_model, config):
        df = extract_evidence_inventory(real_model, config)
        assert len(df) == 227
        assert (df["evidence_level"] == "GENOMIC").sum() == 40
        assert (df["evidence_level"] == "EXCHANGE").sum() == 39

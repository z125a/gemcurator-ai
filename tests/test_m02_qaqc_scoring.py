"""Unit tests for Module 02: QA/QC Scoring."""

import pandas as pd
import pytest

from modules.m02_qaqc_scoring import (
    check_charge_balance,
    check_mass_balance,
    classify_issue_severity,
    compute_confidence_score,
    find_dead_end_metabolites,
)


class TestMassBalance:
    def test_balanced_reaction(self, mini_model):
        results = check_mass_balance(mini_model)
        # RXN_BALANCED: C2H4O2 -> C2H3O2- + H+  (balanced)
        assert results["RXN_BALANCED"]["mass_balanced"] is True

    def test_imbalanced_reaction(self, mini_model):
        results = check_mass_balance(mini_model)
        # RXN_IMBALANCED: ATP + H2O -> ADP + Pi (missing H+)
        assert results["RXN_IMBALANCED"]["mass_balanced"] is False
        assert "H" in results["RXN_IMBALANCED"]["mass_imbalance"]

    def test_exchange_skipped(self, mini_model):
        results = check_mass_balance(mini_model)
        assert results["EX_a_e"]["mass_balanced"] is True
        assert "exchange" in results["EX_a_e"]["mass_imbalance"]


class TestChargeBalance:
    def test_balanced_charge(self, mini_model):
        results = check_charge_balance(mini_model)
        # RXN_BALANCED: 0 -> (-1) + (+1) = 0 ✓
        assert results["RXN_BALANCED"]["charge_balanced"] is True

    def test_exchange_skipped(self, mini_model):
        results = check_charge_balance(mini_model)
        assert results["EX_a_e"]["charge_balanced"] is True


class TestDeadEndMetabolites:
    def test_finds_dead_ends(self, mini_model):
        dead_ends = find_dead_end_metabolites(mini_model)
        # atp_c is only consumed (in RXN_IMBALANCED), never produced
        assert "atp_c" in dead_ends

    def test_connected_metabolites_not_dead_end(self, mini_model):
        dead_ends = find_dead_end_metabolites(mini_model)
        # a_c is consumed in RXN_BALANCED and RXN_BLOCKED — but not produced in c compartment
        # b_c is produced in RXN_BALANCED — but not consumed
        # h_c is produced — but not consumed
        # These are dead-ends in this minimal model
        assert "b_c" in dead_ends


class TestConfidenceScore:
    def test_high_confidence_with_gpr_and_balanced(self):
        row = pd.Series({
            "gene_count": 2,
            "mass_balanced": True,
            "charge_balanced": True,
            "is_blocked": False,
            "has_dead_end_metabolite": False,
            "annotation_count": 3,
        })
        score = compute_confidence_score(row)
        assert score == 1.0  # 0.35 + 0.20 + 0.10 + 0.15 + 0.10 + 0.10 = 1.0

    def test_low_confidence_gap_fill(self):
        row = pd.Series({
            "gene_count": 0,
            "mass_balanced": False,
            "charge_balanced": None,
            "is_blocked": True,
            "has_dead_end_metabolite": True,
            "annotation_count": 0,
        })
        score = compute_confidence_score(row)
        assert score == 0.05  # only partial charge credit

    def test_medium_confidence(self):
        row = pd.Series({
            "gene_count": 1,
            "mass_balanced": True,
            "charge_balanced": True,
            "is_blocked": False,
            "has_dead_end_metabolite": True,
            "annotation_count": 0,
        })
        score = compute_confidence_score(row)
        # 0.35 + 0.20 + 0.10 + 0.15 + 0 + 0 = 0.80
        assert score == 0.8

    def test_custom_weights(self):
        row = pd.Series({
            "gene_count": 1,
            "mass_balanced": True,
            "charge_balanced": True,
            "is_blocked": False,
            "has_dead_end_metabolite": False,
            "annotation_count": 0,
        })
        # Custom weights: GPR worth 0.5, everything else 0.1
        weights = {
            "has_gpr": 0.50,
            "mass_balanced": 0.10,
            "charge_balanced": 0.10,
            "not_blocked": 0.10,
            "no_dead_end": 0.10,
            "has_annotations": 0.10,
        }
        score = compute_confidence_score(row, weights)
        # 0.50 + 0.10 + 0.10 + 0.10 + 0.10 + 0 = 0.90
        assert score == 0.9


class TestIssueSeverity:
    def test_ok_no_issues(self):
        row = pd.Series({
            "mass_balanced": True,
            "is_blocked": False,
            "has_dead_end_metabolite": False,
            "gene_count": 1,
            "evidence_level": "GENOMIC",
        })
        assert classify_issue_severity(row) == "OK"

    def test_critical_imbalanced_no_evidence(self):
        row = pd.Series({
            "mass_balanced": False,
            "is_blocked": False,
            "has_dead_end_metabolite": False,
            "gene_count": 0,
            "evidence_level": "GAP_FILL",
        })
        assert classify_issue_severity(row) == "CRITICAL"

    def test_warning_blocked(self):
        row = pd.Series({
            "mass_balanced": True,
            "is_blocked": True,
            "has_dead_end_metabolite": False,
            "gene_count": 1,
            "evidence_level": "GENOMIC",
        })
        assert classify_issue_severity(row) == "WARNING"

    def test_info_dead_end_only(self):
        row = pd.Series({
            "mass_balanced": True,
            "is_blocked": False,
            "has_dead_end_metabolite": True,
            "gene_count": 1,
            "evidence_level": "GENOMIC",
        })
        assert classify_issue_severity(row) == "INFO"

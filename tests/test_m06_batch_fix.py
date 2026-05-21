"""Unit tests for Module 06: Batch Fix Applier."""

import cobra
import pandas as pd
import pytest

from modules.m06_batch_fix import (
    fix_add_proton,
    fix_add_water,
    fix_unblock_reaction,
)


class TestFixAddProton:
    def test_adds_proton_to_imbalanced(self, mini_model):
        """RXN_IMBALANCED is missing H+ — fix should add it."""
        result = fix_add_proton(mini_model, "RXN_IMBALANCED")
        assert result["applied"] is True
        assert "H+" in result["action"] or "h_c" in result["action"]

        # Verify balance after fix
        rxn = mini_model.reactions.get_by_id("RXN_IMBALANCED")
        h_balance = 0
        for met, coeff in rxn.metabolites.items():
            h_balance += coeff * met.elements.get("H", 0)
        assert abs(h_balance) < 1e-6

    def test_skips_already_balanced(self, mini_model):
        """RXN_BALANCED should not be modified."""
        result = fix_add_proton(mini_model, "RXN_BALANCED")
        assert result["applied"] is False
        assert "already balanced" in result["reason"]


class TestFixAddWater:
    def test_no_o_imbalance_skips(self, mini_model):
        """If no O imbalance, water fix should not apply."""
        # RXN_BALANCED has no O imbalance
        result = fix_add_water(mini_model, "RXN_BALANCED")
        assert result["applied"] is False


class TestFixUnblockReaction:
    def test_blocked_zero_bounds(self, mini_model):
        """Reaction with 0,0 bounds should not be unblocked (intentional)."""
        result = fix_unblock_reaction(mini_model, "RXN_BLOCKED")
        assert result["applied"] is False
        assert "intentional" in result["reason"]


class TestFixPreservesGrowth:
    def test_fix_does_not_break_model(self, real_model):
        """Applying proton fix should not break model growth."""
        # Get original growth
        orig_sol = real_model.optimize()
        orig_growth = orig_sol.objective_value

        # Apply a fix to a known imbalanced reaction
        if "PPS" in [r.id for r in real_model.reactions]:
            fix_add_proton(real_model, "PPS")

            # Check growth preserved
            new_sol = real_model.optimize()
            assert new_sol.status == "optimal"
            # Growth should not drop more than 10%
            assert new_sol.objective_value >= orig_growth * 0.9

"""Unit tests for Module 08: Consistency Check."""

import pytest

from modules.m08_consistency_check import (
    closed_model_growth_test,
    find_unconserved_metabolites,
)


class TestClosedModelGrowth:
    def test_mini_model_no_leak(self, mini_model):
        """Mini model should not grow with closed exchanges."""
        result = closed_model_growth_test(mini_model)
        # Mini model has no proper objective that can grow from nothing
        assert result["closed_model_growth"] < 1e-6

    def test_real_model_no_leak(self, real_model):
        """Real model should not have energy-generating loops."""
        result = closed_model_growth_test(real_model)
        assert result["has_leak"] is False


class TestUnconservedMetabolites:
    def test_finds_dead_ends_in_mini(self, mini_model):
        """Mini model has several unconserved metabolites."""
        unconserved = find_unconserved_metabolites(mini_model)
        # atp_c, adp_c, pi_c, h2o_c are only consumed/produced
        assert len(unconserved) > 0

    def test_unconserved_have_required_fields(self, mini_model):
        unconserved = find_unconserved_metabolites(mini_model)
        if unconserved:
            item = unconserved[0]
            assert "metabolite_id" in item
            assert "issue" in item
            assert item["issue"] in ("only_produced", "only_consumed")

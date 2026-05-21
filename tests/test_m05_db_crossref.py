"""Unit tests for Module 05: Database Cross-Reference."""

import pytest

from modules.m05_db_crossref import (
    ENZYME_EC_MAP,
    guess_ec_from_name,
)


class TestGuessEcFromName:
    def test_exact_match(self):
        assert guess_ec_from_name("Hexokinase") == "2.7.1.1"

    def test_case_insensitive(self):
        assert guess_ec_from_name("CITRATE SYNTHASE") == "2.3.3.1"

    def test_partial_match(self):
        assert guess_ec_from_name("Pyruvate kinase (PK)") == "2.7.1.40"

    def test_no_match(self):
        assert guess_ec_from_name("Unknown enzyme XYZ") == ""

    def test_empty_string(self):
        assert guess_ec_from_name("") == ""

    def test_none_input(self):
        assert guess_ec_from_name(None) == ""


class TestEnzymeEcMap:
    def test_map_not_empty(self):
        assert len(ENZYME_EC_MAP) > 20

    def test_ec_format(self):
        for name, ec in ENZYME_EC_MAP.items():
            parts = ec.split(".")
            assert len(parts) == 4, f"Invalid EC format for {name}: {ec}"
            for p in parts:
                assert p.isdigit(), f"Non-numeric EC part for {name}: {ec}"

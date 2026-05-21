"""
Shared fixtures for GEMCurator-AI tests.
"""

import pytest
import cobra
from pathlib import Path


@pytest.fixture
def config():
    """Minimal test config."""
    return {
        "project": {"name": "GEMCurator-AI", "version": "0.1.0"},
        "model": {"path": "../rpalustris-gem/models/iRpa_curated.xml", "format": "sbml"},
        "output": {
            "base_dir": "output",
            "evidence_table": "output/evidence_inventory.csv",
            "qaqc_report": "output/qaqc_report.csv",
            "ai_suggestions": "output/ai_suggestions.csv",
        },
        "modules": {
            "evidence_extractor": {
                "extract_gpr": True,
                "extract_sbo": True,
                "extract_notes": True,
                "extract_miriam": True,
                "extract_subsystem": True,
            },
            "qaqc": {"min_confidence": 0.3, "require_gpr": True},
            "ai_review": {"provider": "openai", "model": "gpt-4o", "max_reactions_per_batch": 20, "temperature": 0.2},
        },
    }


@pytest.fixture
def mini_model():
    """Create a minimal COBRA model for unit testing (no file I/O needed)."""
    model = cobra.Model("test_mini")

    # Metabolites
    a_c = cobra.Metabolite("a_c", name="A", formula="C2H4O2", charge=0, compartment="c")
    b_c = cobra.Metabolite("b_c", name="B", formula="C2H3O2", charge=-1, compartment="c")
    h_c = cobra.Metabolite("h_c", name="H+", formula="H", charge=1, compartment="c")
    h2o_c = cobra.Metabolite("h2o_c", name="Water", formula="H2O", charge=0, compartment="c")
    atp_c = cobra.Metabolite("atp_c", name="ATP", formula="C10H12N5O13P3", charge=-4, compartment="c")
    adp_c = cobra.Metabolite("adp_c", name="ADP", formula="C10H12N5O10P2", charge=-3, compartment="c")
    pi_c = cobra.Metabolite("pi_c", name="Phosphate", formula="HO4P", charge=-2, compartment="c")

    # Reaction 1: balanced, with GPR
    rxn1 = cobra.Reaction("RXN_BALANCED")
    rxn1.name = "Balanced reaction"
    rxn1.gene_reaction_rule = "gene_A"
    rxn1.add_metabolites({a_c: -1, b_c: 1, h_c: 1})  # C2H4O2 -> C2H3O2- + H+
    rxn1.lower_bound = 0
    rxn1.upper_bound = 1000

    # Reaction 2: imbalanced (missing H+), no GPR
    rxn2 = cobra.Reaction("RXN_IMBALANCED")
    rxn2.name = "Imbalanced reaction"
    rxn2.add_metabolites({atp_c: -1, h2o_c: -1, adp_c: 1, pi_c: 1})
    # ATP + H2O -> ADP + Pi (missing H+, so H imbalanced)
    rxn2.lower_bound = 0
    rxn2.upper_bound = 1000

    # Reaction 3: blocked (bounds = 0)
    rxn3 = cobra.Reaction("RXN_BLOCKED")
    rxn3.name = "Blocked reaction"
    rxn3.add_metabolites({a_c: -1, b_c: 1, h_c: 1})
    rxn3.lower_bound = 0
    rxn3.upper_bound = 0

    # Exchange reaction
    rxn_ex = cobra.Reaction("EX_a_e")
    rxn_ex.name = "A exchange"
    a_e = cobra.Metabolite("a_e", name="A_ext", formula="C2H4O2", charge=0, compartment="e")
    rxn_ex.add_metabolites({a_e: -1})
    rxn_ex.lower_bound = -1000
    rxn_ex.upper_bound = 1000

    model.add_reactions([rxn1, rxn2, rxn3, rxn_ex])

    # Objective (dummy)
    model.objective = "RXN_BALANCED"

    return model


@pytest.fixture
def real_model():
    """Load the real iRpa model (skip if file not available)."""
    model_path = Path(__file__).parent.parent / ".." / "rpalustris-gem" / "models" / "iRpa_curated.xml"
    if not model_path.exists():
        pytest.skip(f"Real model not found: {model_path}")
    return cobra.io.read_sbml_model(str(model_path))

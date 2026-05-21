"""Unit tests for model I/O module."""

import pytest
from pathlib import Path

from modules.model_io import detect_format, load_model


class TestDetectFormat:
    def test_xml(self):
        assert detect_format("model.xml") == "sbml"

    def test_sbml(self):
        assert detect_format("model.sbml") == "sbml"

    def test_json(self):
        assert detect_format("model.json") == "json"

    def test_yaml(self):
        assert detect_format("model.yml") == "yaml"
        assert detect_format("model.yaml") == "yaml"

    def test_mat(self):
        assert detect_format("model.mat") == "mat"

    def test_unsupported(self):
        with pytest.raises(ValueError, match="Unsupported"):
            detect_format("model.txt")

    def test_path_with_dirs(self):
        assert detect_format("/home/user/models/ecoli.xml") == "sbml"


class TestLoadModel:
    def test_load_sbml(self, real_model):
        """Real model loads correctly via load_model."""
        model_path = Path(__file__).parent.parent / ".." / "rpalustris-gem" / "models" / "iRpa_curated.xml"
        if not model_path.exists():
            pytest.skip("Model not available")
        model = load_model(str(model_path))
        assert model.id == "iRpa_curated"
        assert len(model.reactions) == 227

    def test_file_not_found(self):
        with pytest.raises(FileNotFoundError):
            load_model("/nonexistent/model.xml")

"""Tests for POST /api/molecules/classify and classify_molecule()."""
from __future__ import annotations

import pytest

from app.services.molecules_service import classify_molecule


# ---------------------------------------------------------------------------
# Unit tests – service function
# ---------------------------------------------------------------------------

class TestClassifyMoleculeService:
    """Direct tests for classify_molecule()."""

    def test_glycine_like(self):
        """NCC(=O)O is an amino-acid backbone with no dummy atoms."""
        res = classify_molecule("NCC(=O)O")
        assert res["is_amino_acid"] is True
        assert res["dummy_atom_count"] == 0
        assert res["is_cap"] is False
        assert res["type"] == "aa"
        # No numbered dummies → no rgroup hints
        assert res["rgroup_hints"] is None
        assert res["form_prefill"] is None

    def test_alanine(self):
        """Standard alanine SMILES."""
        res = classify_molecule("N[C@@H](C)C(=O)O")
        assert res["is_amino_acid"] is True
        assert res["type"] == "aa"

    def test_cap_like(self):
        """Single dummy atom ⇒ cap."""
        res = classify_molecule("[*]C(=O)O")
        assert res["dummy_atom_count"] == 1
        assert res["is_cap"] is True
        assert res["type"] == "cap"

    def test_multi_dummy(self):
        """Two dummy atoms ⇒ not a cap, likely 'other'."""
        res = classify_molecule("[*]CC[*]")
        assert res["dummy_atom_count"] == 2
        assert res["is_cap"] is False
        assert res["type"] == "other"

    def test_aa_with_dummies(self):
        """Amino-acid backbone with two dummy atoms → still type 'aa' (cap only when exactly 1)."""
        res = classify_molecule("[*]N[C@@H](C)C(=O)[*]")
        assert res["is_amino_acid"] is True
        assert res["dummy_atom_count"] == 2
        assert res["is_cap"] is False
        assert res["type"] == "aa"

    def test_aa_with_numbered_dummies_rgroup_hints(self):
        """Numbered dummies → rgroup_hints + form_prefill are populated."""
        res = classify_molecule("[11*]N[C@@H](C)C(=O)[5*]")
        assert res["is_amino_acid"] is True
        assert res["type"] == "aa"

        hints = res["rgroup_hints"]
        assert hints is not None
        assert len(hints) == 2

        nter = next(h for h in hints if h["terminus"] == "nter")
        cter = next(h for h in hints if h["terminus"] == "cter")

        assert nter["isotope"] == 11
        assert nter["label"] == 1
        assert nter["leaving"] == "H"

        assert cter["isotope"] == 5
        assert cter["label"] == 2
        assert cter["leaving"] == "OH"

        # form_prefill keys should match frontend convention
        fp = res["form_prefill"]
        assert fp["groupLabel_11"] == "1"
        assert fp["groupLeaving_11"] == "H"
        assert fp["groupLabel_5"] == "2"
        assert fp["groupLeaving_5"] == "OH"

    def test_aa_with_realistic_smiles(self):
        """The exact SMILES shape the frontend sends."""
        smi = "[4*]N([H])OC([H])([H])C([H])([H])[H]"
        res = classify_molecule(smi)
        # Regardless of exact AA match, dummy count should be correct
        assert res["dummy_atom_count"] == 1

    def test_benzene_other(self):
        res = classify_molecule("c1ccccc1")
        assert res["is_amino_acid"] is False
        assert res["dummy_atom_count"] == 0
        assert res["type"] == "other"
        assert res["rgroup_hints"] is None

    def test_invalid_smiles_raises(self):
        with pytest.raises(ValueError, match="valid"):
            classify_molecule("not_a_smiles!!!")

    def test_empty_smiles_raises(self):
        with pytest.raises(ValueError):
            classify_molecule("")


# ---------------------------------------------------------------------------
# Endpoint (integration) tests
# ---------------------------------------------------------------------------

class TestClassifyEndpoint:
    """Tests that hit the Flask route via the test client."""

    def test_glycine_200(self, client):
        res = client.post("/api/molecules/classify", json={"smiles": "NCC(=O)O"})
        assert res.status_code == 200
        data = res.get_json()["data"]
        assert data["is_amino_acid"] is True
        assert data["type"] == "aa"
        assert data["dummy_atom_count"] == 0

    def test_cap_200(self, client):
        res = client.post("/api/molecules/classify", json={"smiles": "[*]C(=O)O"})
        assert res.status_code == 200
        data = res.get_json()["data"]
        assert data["is_cap"] is True
        assert data["type"] == "cap"

    def test_multi_dummy_200(self, client):
        res = client.post("/api/molecules/classify", json={"smiles": "[*]CC[*]"})
        assert res.status_code == 200
        data = res.get_json()["data"]
        assert data["dummy_atom_count"] == 2
        assert data["is_cap"] is False
        assert data["type"] == "other"

    def test_numbered_dummy_aa_200(self, client):
        res = client.post(
            "/api/molecules/classify",
            json={"smiles": "[11*]N[C@@H](C)C(=O)[5*]"},
        )
        assert res.status_code == 200
        data = res.get_json()["data"]
        assert data["type"] == "aa"
        assert data["rgroup_hints"] is not None
        assert data["form_prefill"]["groupLabel_11"] == "1"
        assert data["form_prefill"]["groupLeaving_5"] == "OH"

    def test_invalid_smiles_400(self, client):
        res = client.post("/api/molecules/classify", json={"smiles": "INVALID!!!"})
        assert res.status_code == 400
        assert "error" in res.get_json()

    def test_missing_smiles_400(self, client):
        res = client.post("/api/molecules/classify", json={})
        assert res.status_code == 400

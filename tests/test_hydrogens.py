"""prepare_hydrogens: protonation switch, explicit H, protonation failure (hydrogen-handling step 1)."""

import pytest
from rdkit import Chem

from app.lib import hydrogens
from app.lib.hydrogens import prepare_hydrogens

BILN = "K-D-C-H"


@pytest.fixture(scope="module")
def heavy_mol():
    try:
        from app.lib.conformer import get_molecule

        rd_mol, _pp, _seq = get_molecule(BILN)
    except Exception as exc:  # noqa: BLE001
        pytest.skip(f"monomer library unavailable: {exc}")
    return rd_mol


def _charges(mol):
    return sorted((a.GetPDBResidueInfo().GetName().strip(), a.GetFormalCharge())
                  for a in mol.GetAtoms() if a.GetFormalCharge())


def _h_names(mol):
    return {a.GetPDBResidueInfo().GetName().strip() for a in mol.GetAtoms() if a.GetAtomicNum() == 1}


def test_protonated_molecule_is_charged_with_named_explicit_hydrogens(heavy_mol):
    mol, warnings = prepare_hydrogens(Chem.Mol(heavy_mol), is_protonated=True, ph_value=7.4)
    assert warnings == []
    assert _charges(mol) == [("N", 1), ("NZ", 1), ("OD2", -1), ("OXT", -1)]
    assert all(a.GetNumImplicitHs() == 0 for a in mol.GetAtoms())
    assert {"H1", "H2", "H3", "HZ1", "HZ2", "HZ3"} <= _h_names(mol)


def test_neutral_molecule_has_no_charges(heavy_mol):
    mol, warnings = prepare_hydrogens(Chem.Mol(heavy_mol), is_protonated=False)
    assert warnings == [] and _charges(mol) == []
    assert all(a.GetNumImplicitHs() == 0 for a in mol.GetAtoms())
    names = _h_names(mol)
    assert {"HZ2", "HZ3", "HD2", "HXT"} <= names and "HZ1" not in names


def test_protonation_failure_returns_the_neutral_molecule_and_a_warning(heavy_mol, monkeypatch):
    def _fail(*_a, **_k):
        raise ValueError("graph changed")

    monkeypatch.setattr(hydrogens, "protonate_romol_for_ph", _fail)
    events = []
    mol, warnings = prepare_hydrogens(
        Chem.Mol(heavy_mol), is_protonated=True, ph_value=5.0, progress_callback=events.append
    )
    assert _charges(mol) == [] and any(a.GetAtomicNum() == 1 for a in mol.GetAtoms())
    warning, = warnings
    assert warning["code"] == "protonation_failed" and warning["ph_value"] == 5.0
    assert "graph changed" in warning["message"]
    assert [e["stage"] for e in events] == ["protonation"]


def test_add_hs_false_leaves_the_hydrogens_to_the_caller(heavy_mol):
    mol, _ = prepare_hydrogens(Chem.Mol(heavy_mol), is_protonated=False, add_hs=False)
    assert mol.GetNumAtoms() == heavy_mol.GetNumAtoms()

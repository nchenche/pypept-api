from types import SimpleNamespace

from rdkit import Chem

from app.services.pypept_service import (
    _attachment_leaving_groups,
    _expose_attachment_hydrogens,
)


def test_attachment_leaving_groups_resolves_rgroup_slots():
    molecule = SimpleNamespace(
        monomers=[
            {
                "res-idx": "C-0",
                "m_Rgroups": ["H", "OH", "H", None],
            }
        ]
    )

    leaving_groups = _attachment_leaving_groups(
        molecule,
        attachment_idx={0: "0", 6: "1", 3: "2"},
        residue_from_atom={0: "C-0", 6: "C-0", 3: "C-0"},
    )

    assert leaving_groups == {
        (0, "0"): "H",
        (6, "1"): "OH",
        (3, "2"): "H",
    }


def test_expose_attachment_hydrogens_preserves_h2s_behavior():
    mol = Chem.MolFromSmiles("S")

    exposed, attachment_idx, residue_from_atom = _expose_attachment_hydrogens(
        mol,
        attachment_idx={0: ["0", "1"]},
        residue_from_atom={0: "H2S-0"},
        leaving_groups={(0, "0"): "H", (0, "1"): "H"},
    )

    assert exposed.GetNumAtoms() == 3
    assert 0 not in attachment_idx
    assert set(attachment_idx.values()) == {"0", "1"}

    dummy_indices = sorted(attachment_idx)
    for atom_idx in dummy_indices:
        atom = exposed.GetAtomWithIdx(atom_idx)
        assert atom.GetAtomicNum() == 0
        assert atom.GetProp("atomLabel") == "H"
        assert residue_from_atom[atom_idx] == "H2S-0"


def test_expose_attachment_hydrogens_keeps_oh_on_parent_oxygen():
    mol = Chem.MolFromSmiles("CO")
    oxygen_idx = 1

    exposed, attachment_idx, residue_from_atom = _expose_attachment_hydrogens(
        mol,
        attachment_idx={oxygen_idx: "1"},
        residue_from_atom={oxygen_idx: "MeOH-0"},
        leaving_groups={(oxygen_idx, "1"): "OH"},
    )

    assert exposed.GetNumAtoms() == mol.GetNumAtoms()
    assert attachment_idx == {oxygen_idx: "1"}
    assert residue_from_atom == {oxygen_idx: "MeOH-0"}
    assert exposed.GetAtomWithIdx(oxygen_idx).GetProp("atomLabel") == "OH"
    assert all(atom.GetAtomicNum() != 0 for atom in exposed.GetAtoms())


def test_expose_attachment_hydrogens_uses_legacy_behavior_without_metadata():
    mol = Chem.MolFromSmiles("S")

    exposed, attachment_idx, residue_from_atom = _expose_attachment_hydrogens(
        mol,
        attachment_idx={0: ["0", "1"]},
        residue_from_atom={0: "H2S-0"},
    )

    assert exposed.GetNumAtoms() == 3
    assert 0 not in attachment_idx
    assert set(attachment_idx.values()) == {"0", "1"}
    assert all(
        exposed.GetAtomWithIdx(atom_idx).GetProp("atomLabel") == "H"
        for atom_idx in attachment_idx
    )
    assert all(residue_from_atom[atom_idx] == "H2S-0" for atom_idx in attachment_idx)
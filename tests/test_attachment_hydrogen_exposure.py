from pathlib import Path
from types import SimpleNamespace

import pytest
from lxml import etree
from pypeptdb.core.sequence import get_monomer_info
from rdkit import Chem

from app.services.pypept_service import (
    _attachment_leaving_groups,
    _expose_attachment_hydrogens,
    generate_2d_depiction,
)


@pytest.fixture
def sugar_library(monkeypatch):
    records = get_monomer_info(str(Path(__file__).parent / "data" / "attachment_sugars.sdf"))
    monkeypatch.setattr(
        "pypeptdb.core.sequence.load_sdf_data_from_db",
        lambda **kwargs: records,
    )
    return records


@pytest.mark.parametrize("sequence", ["aMan2", "aManC2ax", "aMan2.aManC2ax"])
@pytest.mark.parametrize("mode", ["local", "rdkit"])
@pytest.mark.parametrize("protonated", [False, True])
def test_sugar_svg_targets_exact_oh_with_existing_classes(
    sugar_library, sequence, mode, protonated
):
    svg, molecule, output = generate_2d_depiction(
        sequence, mode=mode, is_protonated=protonated
    )
    root = etree.fromstring(svg.encode())
    namespaces = {"svg": "http://www.w3.org/2000/svg"}
    groups = root.xpath(".//svg:g[contains(@class, 'indices_')]", namespaces=namespaces)
    symbols = sequence.split(".")
    assert len(groups) == len(symbols)
    expected_targets = {}
    for position, symbol in enumerate(symbols):
        local_target = sugar_library.loc[symbol, "m_RgroupIdx"][0]
        target = position * 12 + local_target
        expected_targets[target] = "0"
        residue = f"{symbol}-{position}"
        group = next(group for group in groups if f"indices_{residue}_0" in group.get("class").split())
        assert set(group.get("class").split()) == {
            "r-group", f"atom-{target}", f"indices_{residue}_0"
        }
        paths = group.findall("svg:path", namespaces)
        assert paths
        for path in paths:
            assert set(path.get("class").split()) == {
                f"atom-{target}", "r-group", f"{residue}_0"
            }
        oxygen = output.GetAtomWithIdx(target)
        assert oxygen.GetAtomicNum() == 8
        assert oxygen.GetTotalNumHs(includeNeighbors=True) == 1
        assert sum(neighbor.GetAtomicNum() > 1 for neighbor in oxygen.GetNeighbors()) == 1
        assert oxygen.GetProp("resname") == residue
    assert molecule.attachment_idx == expected_targets


@pytest.mark.parametrize("protonated", [False, True])
def test_consumed_sugar_rgroups_keep_bond_svg_classes(sugar_library, protonated):
    svg, molecule, output = generate_2d_depiction(
        "aMan2(1,1).aManC2ax(1,1)", is_protonated=protonated
    )
    root = etree.fromstring(svg.encode())
    namespaces = {"svg": "http://www.w3.org/2000/svg"}
    assert molecule.attachment_idx == {}
    assert not root.xpath(".//svg:g[contains(@class, 'indices_')]", namespaces=namespaces)
    groups = root.xpath(".//svg:g[starts-with(@class, 'bond ')]", namespaces=namespaces)
    assert len(groups) == 1
    classes = set(groups[0].get("class").split())
    assert {"bond", "residues_aMan2-0_aManC2ax-1", "rgroups_1_1", "type-other"} <= classes
    atoms_class = next(value for value in classes if value.startswith("atoms_"))
    assert set(atoms_class.removeprefix("atoms_").split("-")) == {"0", "15"}
    assert molecule.bonds[0]["atoms"] == [0, 15]
    assert output.GetBondBetweenAtoms(0, 15) is not None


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
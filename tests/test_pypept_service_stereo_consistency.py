from __future__ import annotations

import pytest
from rdkit import Chem
from pypeptdb.core.sequence import Sequence
from pypeptdb.utils.data_pypept import load_sdf_data_from_db

from app.lib.molecules import protonate_romol_for_ph
from app.services.pypept_service import (
    _to_smiles,
    generate_2d_depiction,
    generate_conformer,
)


def _chiral_signature(mol: Chem.Mol) -> list[tuple[int, str]]:
    return Chem.FindMolChiralCenters(
        mol,
        includeUnassigned=True,
        includeCIP=True,
    )


def test_abu_stereo_consistent_between_protonation_modes() -> None:
    _, _, non_protonated = generate_2d_depiction(
        sequence="Abu",
        is_protonated=False,
    )
    _, _, protonated = generate_2d_depiction(
        sequence="Abu",
        is_protonated=True,
    )

    assert _chiral_signature(non_protonated) == _chiral_signature(protonated)

    inchi_non = non_protonated.GetProp("InChI")
    inchi_prot = protonated.GetProp("InChI")

    # Both branches should encode identical stereo in the InChI layers.
    assert "/t" in inchi_non and "/m" in inchi_non
    assert "/t" in inchi_prot and "/m" in inchi_prot
    assert inchi_non.split("/t", 1)[1] == inchi_prot.split("/t", 1)[1]


@pytest.mark.parametrize(
    ("smiles", "expected_cip"),
    [("OC[C@H](N)C(=O)O", "S"), ("OC[C@@H](N)C(=O)O", "R")],
)
@pytest.mark.parametrize("add_explicit_h", [False, True])
def test_serine_protonation_preserves_stereo_and_atom_metadata(
    smiles: str, expected_cip: str, add_explicit_h: bool
) -> None:
    original = Chem.MolFromSmiles(smiles)
    assert Chem.FindMolChiralCenters(
        original, useLegacyImplementation=False
    ) == [(2, expected_cip)]
    for atom in original.GetAtoms():
        atom.SetProp("resname", "S-0")
        atom.SetProp("orig_idx", str(atom.GetIdx()))
        atom.SetMonomerInfo(
            Chem.AtomPDBResidueInfo(
                atomName=f" A{atom.GetIdx():<2}",
                residueName="SER",
                residueNumber=1,
                chainId="A",
            )
        )

    protonated, template_smiles = protonate_romol_for_ph(
        original, ph_value=7.4, add_explicit_h=add_explicit_h
    )
    heavy = Chem.RemoveHs(protonated)
    Chem.AssignStereochemistry(heavy, cleanIt=True, force=True)

    assert Chem.FindMolChiralCenters(
        heavy, useLegacyImplementation=False
    ) == [(2, expected_cip)]
    assert Chem.MolToSmiles(heavy) == Chem.MolToSmiles(
        Chem.MolFromSmiles(template_smiles)
    )
    assert heavy.GetAtomWithIdx(3).GetFormalCharge() == 1
    assert heavy.GetAtomWithIdx(6).GetFormalCharge() == -1
    assert protonated.GetNumConformers() == 0
    assert (protonated.GetNumAtoms() > heavy.GetNumAtoms()) == add_explicit_h

    for atom in heavy.GetAtoms():
        source = original.GetAtomWithIdx(atom.GetIdx())
        assert atom.GetAtomicNum() == source.GetAtomicNum()
        assert sorted(neighbor.GetIdx() for neighbor in atom.GetNeighbors()) == sorted(
            neighbor.GetIdx() for neighbor in source.GetNeighbors()
        )
        assert atom.GetProp("orig_idx") == str(atom.GetIdx())
        assert atom.GetProp("resname") == "S-0"
        info = atom.GetPDBResidueInfo()
        assert info.GetName() == source.GetPDBResidueInfo().GetName()
        assert info.GetResidueName() == "SER"
        assert info.GetResidueNumber() == 1
        assert info.GetChainId() == "A"

    for atom in protonated.GetAtoms():
        if atom.GetAtomicNum() == 1:
            assert atom.GetProp("resname") == "S-0"
            assert atom.GetPDBResidueInfo().GetResidueName() == "SER"
    assert Chem.MolToSmiles(original) == Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


@pytest.mark.parametrize("smiles", ["F/C=C/F", "F/C=C\\F"])
def test_protonation_preserves_double_bond_stereo(smiles: str) -> None:
    original = Chem.MolFromSmiles(smiles)

    protonated, _ = protonate_romol_for_ph(original, add_explicit_h=False)

    assert Chem.MolToSmiles(protonated) == Chem.MolToSmiles(original)


_NATURAL_AMINO_ACID_SYMBOLS = [
    symbol
    for letter in "ACDEFGHIKLMNPQRSTVWY"
    for symbol in ((letter,) if letter == "G" else (letter, f"d{letter}"))
]


@pytest.fixture(scope="module")
def natural_amino_acid_sdf_records():
    return load_sdf_data_from_db(
        residues=_NATURAL_AMINO_ACID_SYMBOLS, db_name="pepedit"
    )


def _assert_amino_acid_stereo(
    actual: Chem.Mol, reference: Chem.Mol, label: str, *, from_3d: bool = False
) -> None:
    assert actual is not None, f"{label}: no molecule"
    actual = Chem.Mol(actual)
    if from_3d:
        assert actual.GetNumConformers() > 0, f"{label}: no conformer"
        assert actual.GetConformer().Is3D(), f"{label}: conformer is not 3D"
        Chem.RemoveStereochemistry(actual)
        Chem.AssignStereochemistryFrom3D(actual, replaceExistingTags=True)
    actual = Chem.RemoveHs(actual)
    reference = Chem.Mol(reference)
    Chem.AssignStereochemistry(actual, cleanIt=True, force=True)
    Chem.AssignStereochemistry(reference, cleanIt=True, force=True)

    assert actual.GetNumAtoms() == reference.GetNumAtoms(), label
    assert actual.GetNumBonds() == reference.GetNumBonds(), label
    mapping = actual.GetSubstructMatch(reference, useChirality=False)
    assert len(mapping) == reference.GetNumAtoms(), f"{label}: topology mismatch"
    expected = {
        mapping[atom_idx]: cip
        for atom_idx, cip in Chem.FindMolChiralCenters(
            reference, includeUnassigned=True, useLegacyImplementation=False
        )
    }
    observed = dict(
        Chem.FindMolChiralCenters(
            actual, includeUnassigned=True, useLegacyImplementation=False
        )
    )
    assert observed == expected, f"{label}: expected {expected}, got {observed}"


@pytest.mark.parametrize("symbol", _NATURAL_AMINO_ACID_SYMBOLS)
@pytest.mark.parametrize(
    "representation", ["sdf", "smiles", "3d-unprotonated", "3d-protonated"]
)
def test_natural_amino_acid_stereo_across_representations(
    symbol: str, representation: str, natural_amino_acid_sdf_records, caplog
) -> None:
    """Check the live monomer library against standard L/D configurations."""
    assert symbol in natural_amino_acid_sdf_records.index, f"Missing monomer {symbol}"
    reference = Chem.MolFromFASTA(symbol[-1])
    assert reference is not None
    if symbol.startswith("d"):
        for atom in reference.GetAtoms():
            if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
                atom.InvertChirality()

    label = f"{symbol} {representation}"
    if representation == "sdf":
        record = natural_amino_acid_sdf_records.loc[symbol]
        assert record["natAnalog"] == symbol[-1], label
        actual = Sequence._Sequence__remove_rgroups(
            record["m_Rgroups"], record["m_RgroupIdx"], record["m_romol"]
        )
        Chem.SanitizeMol(actual)
    elif representation == "smiles":
        actual = Chem.MolFromSmiles(_to_smiles(symbol, db_name="pepedit"))
    else:
        success, actual = generate_conformer(
            symbol,
            db_name="pepedit",
            is_protonated=representation == "3d-protonated",
            ph_value=7.4,
            embed_params={"timeout": 10},
            mapping_ratios=[(1.0, 1)],
        )
        assert success, f"{label}: embedding failed"
        assert "falling back to non-protonated" not in caplog.text, label
        _assert_amino_acid_stereo(actual, reference, label, from_3d=True)
        exported = Chem.MolFromMolBlock(actual.GetProp("SDF3D"))
        _assert_amino_acid_stereo(
            exported, reference, f"{label} exported SDF", from_3d=True
        )

    _assert_amino_acid_stereo(actual, reference, label)

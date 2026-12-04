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


# ---------------------------------------------------------------------------
# Output layout (step 2): residue blocks, PDB order, unique and aligned names
# ---------------------------------------------------------------------------

from rdkit.Chem import AllChem  # noqa: E402

from app.lib.hydrogens import _pdb_atom_name, dedupe_atom_names, finalize_output_mol  # noqa: E402


def _built(biln, *, is_protonated=True, embed=True):
    try:
        from app.lib.conformer import get_molecule

        rd_mol, _pp, _seq = get_molecule(biln)
    except Exception as exc:  # noqa: BLE001
        pytest.skip(f"monomer library unavailable: {exc}")
    mol, _ = prepare_hydrogens(rd_mol, is_protonated=is_protonated)
    if embed:
        assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    return mol


def _key(atom):
    info = atom.GetPDBResidueInfo()
    return (info.GetChainId(), info.GetResidueNumber(), info.GetName().strip())


def _atom_records(mol):
    return [ln for ln in Chem.MolToPDBBlock(mol).splitlines() if ln.startswith(("ATOM", "HETATM"))]


def _residue_blocks(mol):
    blocks = []
    for ln in _atom_records(mol):
        res = (ln[21], ln[22:27])
        if not blocks or blocks[-1][0] != res:
            blocks.append((res, []))
        blocks[-1][1].append((ln[12:16].strip(), ln[76:78].strip()))
    return blocks


def _cip(mol):
    mol = Chem.Mol(mol)
    Chem.AssignStereochemistryFrom3D(mol)
    return {_key(a): a.GetProp("_CIPCode") for a in mol.GetAtoms() if a.HasProp("_CIPCode")}


def test_each_residue_is_one_block_in_pdb_order():
    before = _built(BILN)
    after = finalize_output_mol(Chem.Mol(before), no_hydrogens=False)

    blocks = _residue_blocks(after)
    assert [res for res, _ in blocks] == [("A", "   1 "), ("A", "   2 "), ("A", "   3 "), ("A", "   4 ")]
    for _res, atoms in blocks:
        names = [n for n, _el in atoms]
        assert names[:4] == ["N", "CA", "C", "O"]
        elements = [el for _n, el in atoms]
        first_h = elements.index("H")
        assert set(elements[first_h:]) == {"H"}          # heavy atoms first, then the residue's H
    his_heavy = [n for n, el in blocks[-1][1] if el != "H"]
    assert his_heavy[-1] == "OXT"

    conf_b, conf_a = before.GetConformer(), after.GetConformer()
    pos_b = {_key(a): tuple(conf_b.GetAtomPosition(a.GetIdx())) for a in before.GetAtoms()}
    pos_a = {_key(a): tuple(conf_a.GetAtomPosition(a.GetIdx())) for a in after.GetAtoms()}
    assert pos_a == pos_b
    bonds = lambda m: {frozenset((_key(b.GetBeginAtom()), _key(b.GetEndAtom()))) for b in m.GetBonds()}  # noqa: E731
    assert bonds(after) == bonds(before)
    charges = lambda m: {_key(a): a.GetFormalCharge() for a in m.GetAtoms()}  # noqa: E731
    assert charges(after) == charges(before)
    assert _cip(after) == _cip(before) and _cip(after)


def test_without_hydrogens_keeps_blocks_and_charges():
    after = finalize_output_mol(_built(BILN), no_hydrogens=True)
    assert all(a.GetAtomicNum() != 1 for a in after.GetAtoms())
    assert len(_residue_blocks(after)) == 4
    assert sorted(_key(a)[2] for a in after.GetAtoms() if a.GetFormalCharge()) == ["N", "NZ", "OD2", "OXT"]


def test_generic_named_monomers_keep_their_order():
    # NMebAla has generic atom names (C1 N2 ...): no PDB reordering, only grouping.
    before = _built("ac-A-NMebAla-am", is_protonated=False, embed=False)
    heavy = lambda m, res: [_key(a)[2] for a in m.GetAtoms()  # noqa: E731
                            if a.GetAtomicNum() != 1 and a.GetPDBResidueInfo().GetResidueName() == res]
    after = finalize_output_mol(Chem.Mol(before), no_hydrogens=False)
    assert heavy(after, "NM5") == heavy(before, "NM5")
    assert heavy(after, "ACE") == ["C", "O", "C1"]
    assert [res for res, _ in _residue_blocks(after)] == [("A", f"{i:>4} ") for i in range(1, 5)]


def test_crosslinked_chains_keep_their_bonds():
    before = _built("A-C(1,3)-A.G-C(1,3)-G", is_protonated=False)
    after = finalize_output_mol(Chem.Mol(before), no_hydrogens=False)
    bonds = lambda m: {frozenset((_key(b.GetBeginAtom()), _key(b.GetEndAtom()))) for b in m.GetBonds()}  # noqa: E731
    assert bonds(after) == bonds(before)
    blocks = [res for res, _ in _residue_blocks(after)]
    assert len(blocks) == len(set(blocks)) == 6


@pytest.mark.parametrize("biln, resname, duplicate", [("Sta_3xi4xi", "ST0", "H12"), ("NMe2Abz", "NM0", "H11")])
def test_duplicate_names_are_renamed_once_per_clash(biln, resname, duplicate):
    mol = _built(biln, is_protonated=False, embed=False)
    names_before = [_key(a) for a in mol.GetAtoms()]
    assert names_before.count(names_before[0][:2] + (duplicate,)) == 2
    notes = dedupe_atom_names(mol)
    names_after = [_key(a) for a in mol.GetAtoms()]
    assert [(n["residue"].split()[0], n["from"]) for n in notes] == [(resname, duplicate)]
    assert sum(b != a for b, a in zip(names_before, names_after)) == 1
    assert len(set(names_after)) == len(names_after)


@pytest.mark.parametrize("name, element, expected", [
    ("H", "H", " H  "), ("  HA", "H", " HA "), ("  H1", "H", " H1 "), (" HB2", "H", " HB2"),
    ("HD21", "H", "HD21"), ("OXT", "O", " OXT"), ("CL1", "CL", "CL1 "),
])
def test_pdb_atom_name_alignment(name, element, expected):
    assert _pdb_atom_name(name, element) == expected


def test_legacy_pdb_file_matches_the_response(tmp_path):
    from app.services import pypept_service

    _built("A-A", embed=False)  # skips without the monomer library
    outname = str(tmp_path / "s")
    pdb, _smiles, _sdf = pypept_service.generate_pdb("A-D", outname=outname, no_hydrogens=True)
    assert (tmp_path / "s.pdb").read_text() == pdb
    records = [ln for ln in pdb.splitlines() if ln.startswith("ATOM")]
    assert records and all(ln[76:78].strip() != "H" for ln in records)


def test_side_chain_amide_hydrogens_are_numbered_one_two():
    # Asn/Gln (L and D): HD21/HD22, HE21/HE22 in wwPDB and every force field; other NH2 and CH2 unchanged.
    after = finalize_output_mol(_built("K-N-Q-dN-dQ", is_protonated=False, embed=False), no_hydrogens=False)
    h_names = {}
    for atom in after.GetAtoms():
        if atom.GetAtomicNum() == 1:
            info = atom.GetPDBResidueInfo()
            h_names.setdefault(info.GetResidueNumber(), set()).add(info.GetName().strip())
    for resnum in (2, 4):
        assert {"HD21", "HD22", "HB2", "HB3"} <= h_names[resnum] and "HD23" not in h_names[resnum]
    for resnum in (3, 5):
        assert {"HE21", "HE22", "HG2", "HG3"} <= h_names[resnum] and "HE23" not in h_names[resnum]
    assert {"H2", "H3", "HZ2", "HZ3"} <= h_names[1] and not {"H1", "HZ1"} & h_names[1]

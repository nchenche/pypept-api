"""Tests for polymer-residue extraction in ``_chains_from_pdb``.

Verifies that HETATM peptide residues (modified amino acids, D-amino acids,
etc.) are included in the chain residue list when supported by SEQRES,
MODRES, peptide-backbone atom pattern, or CONECT-based covalent linkage,
while waters, ions and unrelated ligands remain excluded.
"""
from __future__ import annotations

from app.services.structures import _chains_from_pdb, _classify_polymer_residues


def _atom(serial, name, resname, chain, resseq, x=0.0, y=0.0, z=0.0, het=False):
    rec = "HETATM" if het else "ATOM  "
    # PDB fixed-width atom record (cols are 1-indexed; here we slice 0-indexed):
    #  1- 6 record, 7-11 serial, 13-16 atom name (left-justified col 13),
    #  18-20 resname, 22 chain, 23-26 resseq, 31-38 x, 39-46 y, 47-54 z,
    #  77-78 element.
    atom_field = f" {name:<3}" if len(name) < 4 else name[:4]
    return (
        f"{rec}{serial:>5} {atom_field} {resname:<3} {chain}"
        f"{resseq:>4}    {x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00 20.00           "
        f"{name[0]:>2}"
    )


def _peptide_residue_atoms(start_serial, resname, chain, resseq, het=False):
    """Emit four backbone atoms (N, CA, C, O) for a residue."""
    base_x = resseq * 3.8
    return [
        _atom(start_serial + 0, "N", resname, chain, resseq, base_x + 0.0, 0.0, 0.0, het),
        _atom(start_serial + 1, "CA", resname, chain, resseq, base_x + 1.0, 0.0, 0.0, het),
        _atom(start_serial + 2, "C", resname, chain, resseq, base_x + 2.0, 0.0, 0.0, het),
        _atom(start_serial + 3, "O", resname, chain, resseq, base_x + 2.5, 1.0, 0.0, het),
    ]


def _build_pdb(records):
    return "\n".join(records) + "\nEND\n"


# --------------------------------------------------------------------------
# Test fixtures
# --------------------------------------------------------------------------

def test_seqres_includes_hetatm_polymer_residues():
    """HETATM residues listed in SEQRES (e.g. NLE, DPN) should be kept."""
    records = [
        "SEQRES   1 A    3  ALA NLE GLY                                              ",
    ]
    records += _peptide_residue_atoms(1, "ALA", "A", 1, het=False)
    records += _peptide_residue_atoms(5, "NLE", "A", 2, het=True)
    records += _peptide_residue_atoms(9, "GLY", "A", 3, het=False)
    # Add a water HETATM that must be excluded
    records.append(_atom(20, "O", "HOH", "A", 100, 50.0, 50.0, 50.0, het=True))

    pdb = _build_pdb(records)
    chains = _chains_from_pdb(pdb)
    assert len(chains) == 1
    chain = chains[0]
    assert chain["id"] == "A"
    resnames = [r["resname"] for r in chain["residues"]]
    assert resnames == ["ALA", "NLE", "GLY"]
    nle = next(r for r in chain["residues"] if r["resname"] == "NLE")
    assert nle["is_modified"] is True
    assert nle["resn"] == "X"
    ala = next(r for r in chain["residues"] if r["resname"] == "ALA")
    assert ala["is_modified"] is False
    assert ala["resn"] == "A"


def test_modres_includes_hetatm_polymer_residue():
    """MODRES-declared HETATM residue should be kept even without SEQRES."""
    records = [
        # MODRES record: cols 13-15 resname, 17 chain, 19-22 resseq
        "MODRES TEST MSE A    2       MET  MODIFIED RESIDUE                          ",
    ]
    records += _peptide_residue_atoms(1, "ALA", "A", 1, het=False)
    # MSE without backbone-atom set complete (only CA + SE) but declared MODRES
    records.append(_atom(5, "CA", "MSE", "A", 2, 7.6, 0.0, 0.0, het=True))
    records.append(_atom(6, "SE", "MSE", "A", 2, 8.5, 1.5, 0.0, het=True))
    records += _peptide_residue_atoms(10, "GLY", "A", 3, het=False)

    pdb = _build_pdb(records)
    chains = _chains_from_pdb(pdb)
    resnames = [r["resname"] for r in chains[0]["residues"]]
    assert "MSE" in resnames
    assert resnames == ["ALA", "MSE", "GLY"]


def test_backbone_atom_heuristic_includes_unannotated_polymer_residue():
    """HETATM residue with full N/CA/C/O backbone is treated as polymer."""
    records = []
    records += _peptide_residue_atoms(1, "ALA", "A", 1, het=False)
    # Modified residue with full peptide backbone, no SEQRES, no MODRES
    records += _peptide_residue_atoms(5, "NLE", "A", 2, het=True)
    records += _peptide_residue_atoms(9, "GLY", "A", 3, het=False)
    # Unrelated HETATM ligand WITHOUT backbone (only stray atoms)
    records.append(_atom(20, "FE", "HEM", "A", 200, 50.0, 50.0, 50.0, het=True))

    pdb = _build_pdb(records)
    chains = _chains_from_pdb(pdb)
    resnames = [r["resname"] for r in chains[0]["residues"]]
    assert resnames == ["ALA", "NLE", "GLY"]
    assert "HEM" not in resnames


def test_conect_propagation_includes_linked_hetatm():
    """A HETATM residue linked via CONECT to a polymer C/N is kept."""
    records = []
    records += _peptide_residue_atoms(1, "ALA", "A", 1, het=False)  # serial 1..4
    # Modified residue with no SEQRES/MODRES and missing one backbone atom (no O)
    # Atoms: N=5, CA=6, C=7
    records.append(_atom(5, "N", "XXX", "A", 2, 7.0, 0.0, 0.0, het=True))
    records.append(_atom(6, "CA", "XXX", "A", 2, 8.0, 0.0, 0.0, het=True))
    records.append(_atom(7, "C", "XXX", "A", 2, 9.0, 0.0, 0.0, het=True))
    records += _peptide_residue_atoms(8, "GLY", "A", 3, het=False)  # N=8, CA=9, C=10, O=11
    # CONECT linking ALA-1.C(serial 3) <-> XXX-2.N(serial 5) and XXX-2.C(7) <-> GLY-3.N(8)
    records.append("CONECT    3    5")
    records.append("CONECT    5    3")
    records.append("CONECT    7    8")
    records.append("CONECT    8    7")

    pdb = _build_pdb(records)
    polymer = _classify_polymer_residues(pdb)
    assert ("A", 2, "") in polymer, polymer

    chains = _chains_from_pdb(pdb)
    resnames = [r["resname"] for r in chains[0]["residues"]]
    assert resnames == ["ALA", "XXX", "GLY"]
    xxx = next(r for r in chains[0]["residues"] if r["resname"] == "XXX")
    assert xxx["is_modified"] is True


def test_solvent_and_free_ligands_excluded():
    """Waters, ions and free ligands must not appear in chain residues."""
    records = []
    records += _peptide_residue_atoms(1, "ALA", "A", 1, het=False)
    records += _peptide_residue_atoms(5, "GLY", "A", 2, het=False)
    # Water
    records.append(_atom(10, "O", "HOH", "A", 100, 50.0, 0.0, 0.0, het=True))
    # Zinc ion (single-atom, no backbone)
    records.append(_atom(11, "ZN", "ZN", "A", 200, 60.0, 0.0, 0.0, het=True))
    # Free ligand without N/CA/C/O pattern and no CONECT to polymer
    records.append(_atom(12, "C1", "BNZ", "A", 300, 70.0, 0.0, 0.0, het=True))
    records.append(_atom(13, "C2", "BNZ", "A", 300, 71.0, 0.0, 0.0, het=True))

    pdb = _build_pdb(records)
    chains = _chains_from_pdb(pdb)
    resnames = [r["resname"] for r in chains[0]["residues"]]
    assert resnames == ["ALA", "GLY"]
    assert "HOH" not in resnames
    assert "ZN" not in resnames
    assert "BNZ" not in resnames


def test_bremelanotide_like_chain_full_sequence():
    """7F55-like chain L: ATOM standard + HETATM NLE/DPN in SEQRES order."""
    records = [
        "SEQRES   1 L    7  NLE ASP HIS DPN ARG TRP LYS                              ",
    ]
    seq = [("NLE", True), ("ASP", False), ("HIS", False), ("DPN", True),
           ("ARG", False), ("TRP", False), ("LYS", False)]
    serial = 1
    for i, (rn, het) in enumerate(seq, start=1):
        records += _peptide_residue_atoms(serial, rn, "L", i, het=het)
        serial += 4

    pdb = _build_pdb(records)
    chains = _chains_from_pdb(pdb)
    assert len(chains) == 1
    chain = chains[0]
    assert chain["id"] == "L"
    assert chain["length"] == 7
    resnames = [r["resname"] for r in chain["residues"]]
    assert resnames == ["NLE", "ASP", "HIS", "DPN", "ARG", "TRP", "LYS"]
    # Modified residues flagged correctly
    by_name = {r["resname"]: r for r in chain["residues"]}
    assert by_name["NLE"]["is_modified"] is True
    assert by_name["DPN"]["is_modified"] is True
    assert by_name["ASP"]["is_modified"] is False
    # Residue numbering preserved
    assert [r["resid"] for r in chain["residues"]] == [1, 2, 3, 4, 5, 6, 7]

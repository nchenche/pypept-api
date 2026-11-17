"""Full-residue template model (plan §2.1, §4.2, PR 7): heavy-atom extraction with altlocs and
designed <-> template atom matching. No Mongo needed."""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from app.lib.embedding.template_model import (
    TemplateResidue,
    extract_slot_residues,
    match_residue,
    match_residue_atoms,
    normalize_resname,
)


def _pdb_lines(seq: str, seed: int = 7) -> list[str]:
    mol = Chem.AddHs(Chem.MolFromSequence(seq))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    return [ln for ln in Chem.MolToPDBBlock(mol).splitlines() if ln.startswith(("ATOM", "HETATM"))]


def _residue_lines(lines, resseq):
    return [ln for ln in lines if int(ln[22:26]) == resseq]


def _with_altloc(line: str, altloc: str, occ: float, dx: float = 0.0) -> str:
    x = float(line[30:38]) + dx
    return line[:16] + altloc + line[17:30] + f"{x:8.3f}" + line[38:54] + f"{occ:6.2f}" + line[60:]


def _slot(resid, observed=True, **kw):
    return {"resid": resid, "icode": "", "resname": kw.get("resname", "ALA"), "observed": observed,
            "break_before": kw.get("break_before", False)}


def _design(seq: str):
    """Designed residue = a peptide built by RDKit (PDB atom names set), with its heavy atoms."""
    mol = Chem.MolFromSequence(seq)
    return mol, [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]


def _template_from(seq: str, *, rename=None, drop=()) -> TemplateResidue:
    lines = _pdb_lines(seq)
    out = []
    for ln in lines:
        name = ln[12:16].strip()
        if ln[76:78].strip() == "H" or name in drop:
            continue
        if rename and name in rename:
            ln = ln[:12] + f" {rename[name]:<3}" + ln[16:]
        out.append(ln)
    return extract_slot_residues("\n".join(out) + "\nEND\n", "A", [_slot(1, resname=out[0][17:20])])[0]


def test_extract_slot_residues_reads_all_heavy_atoms_and_skips_hydrogens():
    lines = _pdb_lines("AFA")
    res = extract_slot_residues("\n".join(lines) + "\nEND\n", "A", [_slot(1), _slot(2, resname="PHE"), _slot(3)])
    phe = res[1]
    assert phe.observed and phe.resname == "PHE"
    assert set(phe.atoms) == {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"}
    assert phe.elements["N"] == "N" and phe.elements["CZ"] == "C"
    assert phe.chirality == "L"
    assert "OXT" in res[2].atoms


def test_extract_slot_residues_resolves_altlocs_by_occupancy_then_first():
    lines = _pdb_lines("AAA")
    ca = next(ln for ln in _residue_lines(lines, 2) if ln[12:16].strip() == "CA")
    cb = next(ln for ln in _residue_lines(lines, 2) if ln[12:16].strip() == "CB")
    alt = {
        ca: [_with_altloc(ca, "A", 0.40, dx=5.0), _with_altloc(ca, "B", 0.60)],
        cb: [_with_altloc(cb, "A", 0.50), _with_altloc(cb, "B", 0.50, dx=5.0)],
    }
    body = [new for ln in lines for new in alt.get(ln, [ln])]
    res = extract_slot_residues("\n".join(body) + "\nEND\n", "A", [_slot(1), _slot(2), _slot(3)])[1]
    assert res.atoms["CA"][0] == pytest.approx(float(ca[30:38]), abs=1e-3)   # occupancy 0.60 wins
    assert res.atoms["CB"][0] == pytest.approx(float(cb[30:38]), abs=1e-3)   # tie: first one


def test_unresolved_and_missing_slots_have_no_atoms():
    lines = _pdb_lines("AAA")
    res = extract_slot_residues("\n".join(lines) + "\nEND\n", "A",
                                [_slot(1), _slot(2, observed=False), _slot(9)])
    assert res[0].atoms and not res[1].atoms and not res[1].observed
    assert not res[2].atoms and not res[2].observed


def test_match_by_name():
    design, idx = _design("F")
    tmpl = _template_from("F")
    m = match_residue(design, idx, tmpl)
    assert m.method == "name" and not m.unmatched_design and not m.unmatched_template
    ca = next(i for i in idx if design.GetAtomWithIdx(i).GetPDBResidueInfo().GetName().strip() == "CA")
    assert match_residue_atoms(design, idx, tmpl)[ca] == tmpl.atoms["CA"]


def test_match_falls_back_to_graph_when_names_differ():
    design, idx = _design("V")
    tmpl = _template_from("V", rename={"CB": "CX", "CG1": "CY"})
    m = match_residue(design, idx, tmpl)
    assert m.method == "graph" and not m.unmatched_design and not m.unmatched_template
    names = {i: design.GetAtomWithIdx(i).GetPDBResidueInfo().GetName().strip() for i in idx}
    cb = next(i for i, n in names.items() if n == "CB")
    assert m.coords[cb] == tmpl.atoms["CX"]
    # The match agreeing with the most names is kept: CG2 stays on CG2.
    cg2 = next(i for i, n in names.items() if n == "CG2")
    assert m.coords[cg2] == tmpl.atoms["CG2"]


def test_missing_template_atoms_are_reported_on_the_design_side():
    design, idx = _design("K")
    tmpl = _template_from("K", drop=("CD", "CE", "NZ"))
    m = match_residue(design, idx, tmpl)
    assert m.method == "name"
    missing = {design.GetAtomWithIdx(i).GetPDBResidueInfo().GetName().strip() for i in m.unmatched_design}
    assert missing == {"CD", "CE", "NZ"}


def test_template_oxt_is_ignored_when_the_design_has_none():
    design, idx = _design("AA")
    first = [i for i in idx if design.GetAtomWithIdx(i).GetPDBResidueInfo().GetResidueNumber() == 1]
    tmpl = _template_from("A")          # single residue: carries OXT
    assert "OXT" in tmpl.atoms
    m = match_residue(design, first, tmpl)
    assert m.method == "name" and not m.unmatched_template and not m.unmatched_design


def test_incompatible_graphs_fail():
    design, idx = _design("S")
    tmpl = _template_from("C")
    m = match_residue(design, idx, tmpl)
    assert m.method == "failed"


def test_normalize_resname_keeps_d_and_modified_residues_distinct():
    assert normalize_resname("MSE") == "MET"
    assert normalize_resname("hid") == "HIS"
    assert normalize_resname("DAL") == "DAL"
    assert normalize_resname("AIB") == "AIB"

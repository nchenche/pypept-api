"""SS quality metrics (`app/lib/embedding/ss_quality.py`) on conformers built from ideal segments."""
import numpy as np
from rdkit import Chem
from rdkit.Geometry import Point3D

from app.lib.embedding.ss_quality import heavy_clashes, ss_quality
from app.lib.embedding.ss_segments import DroppedSegment, find_segments

L_ALA = "N[C@@H](C)C(=O)"


def _backbone(mol):
    patt = Chem.MolFromSmarts("[NX3:1]-[CX4:2]-[CX3:3](=[OX1:4])")
    bb = [{"N": n, "CA": ca, "C": c, "O": o, "chirality": "L"} for n, ca, c, o in mol.GetSubstructMatches(patt)]
    return {0: sorted(bb, key=lambda r: r["N"])}


def _ideal_conformer(n, code):
    """Heavy-atom Ala_n whose conformer is the ideal segment; unanchored atoms (OXT) placed far away."""
    mol = Chem.MolFromSmiles(L_ALA * n + "O")
    bb = _backbone(mol)
    segs, _ = find_segments(mol, bb, [code * n])
    conf = Chem.Conformer(mol.GetNumAtoms())
    for idx in range(mol.GetNumAtoms()):
        conf.SetAtomPosition(idx, Point3D(100.0 + 10.0 * idx, 0.0, 0.0))
    for idx, p in segs[0].anchors.items():
        conf.SetAtomPosition(idx, p)
    mol.AddConformer(conf, assignId=True)
    return mol, bb, segs


def _mirror(mol):
    conf = mol.GetConformer()
    for idx in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(idx)
        conf.SetAtomPosition(idx, Point3D(p.x, p.y, -p.z))


def test_ideal_helix_is_perfect():
    mol, bb, segs = _ideal_conformer(10, "H")
    q = ss_quality(mol, bb, segs, method="ideal_segments")
    assert q["method"] == "ideal_segments" and q["segments"] == [{"chain": 0, "residues": "H1-10"}]
    assert q["helix_hbonds"]["n"] == 6 and q["helix_hbonds"]["fraction_ok"] == 1.0
    assert 3.0 <= q["helix_hbonds"]["mean"] <= 3.1
    assert q["phi_psi"]["n"] == 18 and q["phi_psi"]["max"] < 1e-6
    assert q["heavy_clashes"] == 0
    assert q["stereo_inverted"] == 0
    assert q["dropped"] == []


def test_mirror_helix_is_flagged():
    mol, bb, segs = _ideal_conformer(10, "H")
    _mirror(mol)
    q = ss_quality(mol, bb, segs, method="legacy")
    assert q["stereo_inverted"] == 10
    assert q["phi_psi"]["mae"] > 90  # a left-handed helix: φ, ψ ≈ +57, +47
    assert q["helix_hbonds"]["fraction_ok"] == 1.0  # distances cannot see the mirror


def test_strand_has_no_helix_hbonds_and_dropped_are_listed():
    mol, bb, segs = _ideal_conformer(6, "E")
    dropped = [DroppedSegment(chain=0, code="H", start=7, end=9, reason="conflict")]
    q = ss_quality(mol, bb, segs, method="ideal_segments", dropped=dropped)
    assert q["helix_hbonds"] == {"n": 0, "ok": 0, "fraction_ok": None, "mean": None}
    assert q["phi_psi"]["max"] < 1e-6
    assert q["dropped"] == [{"chain": 0, "residues": "H8-10", "reason": "conflict"}]


def test_heavy_clash_is_counted():
    mol, bb, _ = _ideal_conformer(6, "E")
    pos = mol.GetConformer().GetPositions()
    assert heavy_clashes(mol, pos) == 0
    oxt = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "O" and a.GetDegree() == 1
           and a.GetIdx() not in {r["O"] for r in bb[0]}]
    pos[oxt[0]] = pos[bb[0][0]["CA"]] + np.array([1.0, 0.0, 0.0])  # far apart in the graph
    assert heavy_clashes(mol, pos) > 0  # OXT now overlaps residue 1 (N, CA, C, CB, O ...)

"""Ideal SS builder (`app/lib/embedding/ss_segments.py`): geometry of ideal segments and segment finding.

Pure geometry on SMILES peptides: no Mongo, no embedding.
"""
import numpy as np
import pytest
from rdkit import Chem
from rdkit.Geometry import Point3D

from app.lib.conformer import get_phi_psi
from app.lib.embedding.ss_segments import (
    DroppedSegment,
    SSSegment,
    find_segments,
    ideal_backbone,
)

L_ALA = "N[C@@H](C)C(=O)"
D_ALA = "N[C@H](C)C(=O)"
L_PRO = "N1CCC[C@H]1C(=O)"


def _peptide(*residues):
    return "".join(residues) + "O"


def _dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = np.dot(v, w)
    y = np.dot(np.cross(b1, v), w)
    return float(np.degrees(np.arctan2(y, x)))


def _angle_diff(a, b):
    return abs((a - b + 180.0) % 360.0 - 180.0)


def _backbone(mol, chirality="L"):
    """Backbone dicts in N-to-C order, one list per fragment (chain), as get_backbones returns them."""
    patt = Chem.MolFromSmarts("[NX3:1]-[CX4:2]-[CX3:3](=[OX1:4])")
    frags = Chem.GetMolFrags(mol)
    by_chain = {k: [] for k in range(len(frags))}
    seen = set()
    for n, ca, c, o in mol.GetSubstructMatches(patt):
        if ca in seen:
            continue
        seen.add(ca)
        chain = next(k for k, f in enumerate(frags) if ca in f)
        by_chain[chain].append({"N": n, "CA": ca, "C": c, "O": o, "chirality": chirality})
    for res in by_chain.values():
        res.sort(key=lambda r: r["N"])
    return by_chain


def _pos(p):
    return np.array([p.x, p.y, p.z])


# --- ideal_backbone --------------------------------------------------------------------------


def test_helix_i_i4_hbond_distance():
    phi, psi = get_phi_psi("H", "L")
    bb = ideal_backbone([phi] * 10, [psi] * 10)
    dists = [np.linalg.norm(bb[i]["O"] - bb[i + 4]["N"]) for i in range(6)]
    assert all(3.0 <= d <= 3.1 for d in dists), dists


def test_built_phi_psi_omega_equal_the_targets():
    phis = [-57.0, -120.0, -65.0, 57.0, -80.0, 140.0]
    psis = [-47.0, 120.0, 150.0, 47.0, -30.0, -170.0]
    bb = ideal_backbone(phis, psis)
    for k in range(1, len(bb)):
        phi = _dihedral(bb[k - 1]["C"], bb[k]["N"], bb[k]["CA"], bb[k]["C"])
        omega = _dihedral(bb[k - 1]["CA"], bb[k - 1]["C"], bb[k]["N"], bb[k]["CA"])
        assert _angle_diff(phi, phis[k]) < 1e-6
        assert _angle_diff(omega, 180.0) < 1e-6
    for k in range(len(bb) - 1):
        psi = _dihedral(bb[k]["N"], bb[k]["CA"], bb[k]["C"], bb[k + 1]["N"])
        assert _angle_diff(psi, psis[k]) < 1e-6
    # the last residue's ψ is carried by its O (trans to the next N)
    last = bb[-1]
    assert _angle_diff(_dihedral(last["N"], last["CA"], last["C"], last["O"]), psis[-1] + 180.0) < 1e-6


def test_engh_huber_bonds_and_angles():
    bb = ideal_backbone([-57.0] * 4, [-47.0] * 4, ["L"] * 4)
    for k, r in enumerate(bb):
        assert np.linalg.norm(r["CA"] - r["N"]) == pytest.approx(1.458)
        assert np.linalg.norm(r["C"] - r["CA"]) == pytest.approx(1.525)
        assert np.linalg.norm(r["O"] - r["C"]) == pytest.approx(1.231)
        assert np.linalg.norm(r["CB"] - r["CA"]) == pytest.approx(1.530)
        if k + 1 < len(bb):
            assert np.linalg.norm(bb[k + 1]["N"] - r["C"]) == pytest.approx(1.329)


def test_strand_rise_per_residue():
    phi, psi = get_phi_psi("E", "L")
    bb = ideal_backbone([phi] * 9, [psi] * 9)
    rise = np.linalg.norm(bb[8]["CA"] - bb[0]["CA"]) / 8
    assert 3.2 <= rise <= 3.4


def test_cb_only_for_l_and_d():
    bb = ideal_backbone([-57.0] * 3, [-47.0] * 3, ["L", "achiral", "D"])
    assert "CB" in bb[0] and "CB" not in bb[1] and "CB" in bb[2]
    assert "CB" not in ideal_backbone([-57.0], [-47.0])[0]


def test_length_mismatch_raises():
    with pytest.raises(ValueError):
        ideal_backbone([-57.0, -57.0], [-47.0])
    with pytest.raises(ValueError):
        ideal_backbone([-57.0], [-47.0], ["L", "L"])


# --- find_segments ---------------------------------------------------------------------------


def _cip_from_anchors(mol, segments):
    """CIP codes of the anchored CAs, from a conformer holding only the anchor positions (no Hs)."""
    m = Chem.Mol(mol)
    conf = Chem.Conformer(m.GetNumAtoms())
    for seg in segments:
        for idx, p in seg.anchors.items():
            conf.SetAtomPosition(idx, p)
    m.RemoveAllConformers()
    m.AddConformer(conf, assignId=True)
    Chem.AssignStereochemistryFrom3D(m)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")}


@pytest.mark.parametrize("residue,chirality,cip", [(L_ALA, "L", "S"), (D_ALA, "D", "R")])
def test_cb_handedness_gives_the_input_cip(residue, chirality, cip):
    mol = Chem.MolFromSmiles(_peptide(*[residue] * 5))
    bb = _backbone(mol, chirality)
    segs, dropped = find_segments(mol, bb, ["HHHHH"])
    assert not dropped and len(segs) == 1
    # every CA has its CB anchored
    assert len(segs[0].anchors) == 5 * 5
    got = _cip_from_anchors(mol, segs)
    cas = [r["CA"] for r in bb[0]]
    assert [got[ca] for ca in cas] == [cip] * 5
    # D residues get mirrored targets
    phi_ref = get_phi_psi("H", chirality)[0]
    p = segs[0].anchors
    r1, r2 = bb[0][1], bb[0][2]
    phi = _dihedral(_pos(p[r1["C"]]), _pos(p[r2["N"]]), _pos(p[r2["CA"]]), _pos(p[r2["C"]]))
    assert _angle_diff(phi, phi_ref) < 1e-4


def test_runs_codes_and_too_short():
    mol = Chem.MolFromSmiles(_peptide(*[L_ALA] * 9))
    bb = _backbone(mol)
    segs, dropped = find_segments(mol, bb, ["HHH-E-EEE"])
    assert [(s.code, s.start, s.end) for s in segs] == [("H", 0, 2), ("E", 6, 8)]
    assert [s.label for s in segs] == ["H1-3", "E7-9"]
    assert all(isinstance(s, SSSegment) for s in segs)
    assert dropped == [DroppedSegment(chain=0, code="E", start=4, end=4, reason="too_short")]
    assert mol.GetNumConformers() == 0


def test_all_coil_gives_no_segment():
    mol = Chem.MolFromSmiles(_peptide(*[L_ALA] * 4))
    assert find_segments(mol, _backbone(mol), ["----"]) == ([], [])


def test_proline_phi_is_fixed():
    mol = Chem.MolFromSmiles(_peptide(L_ALA, L_ALA, L_ALA, L_PRO, L_ALA, L_ALA))
    bb = _backbone(mol)
    assert len(bb[0]) == 6
    segs, _ = find_segments(mol, bb, ["HHHHHH"])
    assert len(segs) == 1
    p = segs[0].anchors
    prev, pro = bb[0][2], bb[0][3]
    phi = _dihedral(_pos(p[prev["C"]]), _pos(p[pro["N"]]), _pos(p[pro["CA"]]), _pos(p[pro["C"]]))
    assert phi == pytest.approx(-65.0, abs=1e-4)


def test_two_chains():
    smi = _peptide(*[L_ALA] * 4) + "." + _peptide(*[L_ALA] * 3)
    mol = Chem.MolFromSmiles(smi)
    bb = _backbone(mol)
    assert [len(bb[0]), len(bb[1])] == [4, 3]
    segs, dropped = find_segments(mol, bb, ["HH-H", "EEE"])
    assert [(s.chain, s.code, s.start, s.end) for s in segs] == [(0, "H", 0, 1), (1, "E", 0, 2)]
    assert [(d.chain, d.start, d.reason) for d in dropped] == [(0, 3, "too_short")]
    frags = Chem.GetMolFrags(mol)
    for seg in segs:
        assert set(seg.anchors) <= set(frags[seg.chain])


def test_missing_chain_constraints_mean_coil():
    mol = Chem.MolFromSmiles(_peptide(*[L_ALA] * 3) + "." + _peptide(*[L_ALA] * 3))
    segs, dropped = find_segments(mol, _backbone(mol), ["HHH"])
    assert [(s.chain, s.start, s.end) for s in segs] == [(0, 0, 2)]
    assert dropped == []


def test_segment_split_at_disulfide():
    # A A C A A A C A A, Cys3–Cys7 disulfide: CA–C of residues 3..6 (1-based) is in the ring.
    cys_open, cys_close = "N[C@@H](CS1)C(=O)", "N[C@@H](CS1)C(=O)"
    mol = Chem.MolFromSmiles(_peptide(L_ALA, L_ALA, cys_open, L_ALA, L_ALA, L_ALA, cys_close, L_ALA, L_ALA))
    bb = _backbone(mol)
    assert len(bb[0]) == 9
    segs, dropped = find_segments(mol, bb, ["HHHHHHHHH"])
    assert [(s.start, s.end) for s in segs] == [(0, 1), (2, 5), (6, 8)]
    assert dropped == []


def test_non_amino_acid_residue_breaks_a_run():
    mol = Chem.MolFromSmiles(_peptide(*[L_ALA] * 5))
    bb = _backbone(mol)
    bb[0][2] = {}  # e.g. a non-aa monomer, as get_backbones returns it
    segs, dropped = find_segments(mol, bb, ["HHHHH"])
    assert [(s.start, s.end) for s in segs] == [(0, 1), (3, 4)]
    assert dropped == []

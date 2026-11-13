"""Template-derived bounds, pre-flight conflicts and cis detection (plan §5, PR 6)."""

from __future__ import annotations

import itertools

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from rdkit.Geometry import Point3D

from app.lib.embedding.bounds import (
    anchors_centroid_distance,
    atom_label,
    bounds_digest,
    cis_peptide_bonds,
    default_bounds,
    preflight_conflicts,
    template_bounds,
)

# Ala-Ala-Pro-Ala-Ala (Pro at position 3)
PEPTIDE = "N[C@@H](C)C(=O)N[C@@H](C)C(=O)N1CCC[C@H]1C(=O)N[C@@H](C)C(=O)N[C@@H](C)C(=O)O"
BACKBONE = Chem.MolFromSmarts("[NX3:1][CX4:2][CX3:3](=[OX1:4])")


def _mol(seed=11):
    mol = Chem.AddHs(Chem.MolFromSmiles(PEPTIDE))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    return mol


def _backbone(mol):
    """Residues in chain order: start at the free N-terminus, follow N-CA-C-N."""
    residues = {m[0]: dict(zip(("N", "CA", "C", "O"), m)) for m in mol.GetSubstructMatches(BACKBONE)}
    by_c = {r["C"]: r for r in residues.values()}
    start = next(r for r in residues.values()
                 if not any(nb.GetIdx() in by_c for nb in mol.GetAtomWithIdx(r["N"]).GetNeighbors()))
    chain, cur = [start], start
    while True:
        nxt = next((residues[nb.GetIdx()] for nb in mol.GetAtomWithIdx(cur["C"]).GetNeighbors()
                    if nb.GetIdx() in residues), None)
        if nxt is None:
            return chain
        chain.append(nxt)
        cur = nxt


def _anchors(mol, atoms=("N", "CA", "C", "O"), shift=(0.0, 0.0, 0.0)):
    conf = mol.GetConformer()
    out = {}
    for res in _backbone(mol):
        for name in atoms:
            p = conf.GetAtomPosition(res[name])
            out[res[name]] = Point3D(p.x + shift[0], p.y + shift[1], p.z + shift[2])
    return out


def test_default_bounds_are_ordered():
    bm = default_bounds(_mol())
    n = bm.shape[0]
    upper = bm[np.triu_indices(n, 1)]
    lower = bm.T[np.triu_indices(n, 1)]
    assert np.all(upper >= lower)


def test_squeezed_pair_is_reported_as_conflict():
    mol = _mol()
    anchors = _anchors(mol)
    i, j = sorted(anchors)[0], sorted(anchors)[-1]
    direction = anchors[j] - anchors[i]
    direction.Normalize()
    anchors[j] = anchors[i] + direction * 2.2   # closer than any backbone H-bond
    conflicts = preflight_conflicts(mol, anchors)
    assert any({c.i, c.j} == {i, j} and c.kind == "geometry" for c in conflicts)


def test_short_bonds_are_bond_length_conflicts():
    mol = _mol()
    res = _backbone(mol)
    c, n = res[0]["C"], res[1]["N"]
    anchors = {c: Point3D(0, 0, 0), n: Point3D(1.33, 0, 0)}   # experimental peptide bond length
    conflicts = preflight_conflicts(mol, anchors)
    assert [cf.kind for cf in conflicts] == ["bond_length"]


def test_close_backbone_n_o_pairs_are_hbond_conflicts_listed_after_geometry_ones():
    mol = _mol()
    res = _backbone(mol)
    anchors = {res[0]["O"]: Point3D(0, 0, 0), res[3]["N"]: Point3D(2.8, 0, 0),
               res[0]["CA"]: Point3D(0, 0, 0.5)}
    conflicts = preflight_conflicts(mol, anchors)
    kinds = [c.kind for c in conflicts]
    assert "hbond" in kinds and "geometry" in kinds
    assert kinds == sorted(kinds, key=lambda k: k != "geometry")


@pytest.mark.parametrize("seed", [3, 11, 23])
def test_widened_bounds_contain_every_template_distance(seed):
    mol = _mol(seed)
    anchors = _anchors(_mol(seed + 100))    # a different, real conformation of the same peptide
    bm, info = template_bounds(mol, anchors)
    assert bm is not None and info["smoothing_ok"]
    for a, b in itertools.combinations(sorted(anchors), 2):
        d = (anchors[a] - anchors[b]).Length()
        assert bm[b, a] - 1e-6 <= d <= bm[a, b] + 1e-6


def test_hbond_pairs_relax_the_hydrogen_lower_bound():
    mol = _mol()
    res = _backbone(mol)
    n_atom, o_atom = res[3]["N"], res[0]["O"]
    anchors = {o_atom: Point3D(0, 0, 0), n_atom: Point3D(2.85, 0, 0)}   # helix-like O(i)...N(i+3/4)
    h = next(nb.GetIdx() for nb in mol.GetAtomWithIdx(n_atom).GetNeighbors() if nb.GetAtomicNum() == 1)
    a, b = sorted((h, o_atom))
    default_lower = default_bounds(mol)[b, a]
    bm, info = template_bounds(mol, anchors)
    assert info["hbond_pairs_relaxed"] == 1
    # Smoothing raises it back to the geometric minimum d(N,O) - d(N,H) ~ 1.75 Å, an H-bond distance.
    assert bm[b, a] < 1.9 < default_lower


def test_tolerance_tightens_anchor_pairs_around_the_template():
    mol = _mol()
    anchors = _anchors(mol, atoms=("CA",))
    bm, info = template_bounds(mol, anchors, tolerance=0.3)
    assert bm is not None and info["tightened_pairs"] > 0
    for a, b in itertools.combinations(sorted(anchors), 2):
        d = (anchors[a] - anchors[b]).Length()
        assert d - 0.3 - 1e-6 <= bm[b, a] and bm[a, b] <= d + 0.3 + 1e-6
        assert bm[b, a] <= d <= bm[a, b]


def test_conflicts_are_labelled_and_sorted():
    mol = _mol()
    for atom in mol.GetAtoms():
        atom.SetMonomerInfo(Chem.AtomPDBResidueInfo(atom.GetSymbol(), residueName="ALA", residueNumber=1, chainId="A"))
    anchors = _anchors(mol)
    ids = sorted(anchors)
    anchors[ids[-1]] = anchors[ids[0]] + Point3D(1.0, 0, 0)
    anchors[ids[-2]] = anchors[ids[0]] + Point3D(0, 2.0, 0)
    conflicts = preflight_conflicts(mol, anchors)
    assert conflicts and conflicts == sorted(conflicts, key=lambda c: (c.kind != "geometry", -c.violation))
    assert conflicts[0].label_i.startswith("A:ALA1:")
    assert set(conflicts[0].to_dict()) >= {"i", "j", "label_i", "label_j", "distance", "lower", "upper", "violation"}
    assert atom_label(Chem.MolFromSmiles("CO"), 1) == "O1"


@pytest.mark.parametrize("omega, expected", [(180.0, []), (0.0, [3])])
def test_cis_peptide_bonds_from_anchors(omega, expected):
    mol = _mol()
    res = _backbone(mol)
    conf = mol.GetConformer()
    rdMolTransforms.SetDihedralDeg(conf, res[1]["CA"], res[1]["C"], res[2]["N"], res[2]["CA"], omega)
    cis = cis_peptide_bonds(mol, res, _anchors(mol))
    assert len(cis) == len(expected)
    if expected:
        assert abs(cis[0]["omega_deg"]) < 30.0
    # Missing anchors: the bond is not evaluated.
    partial = _anchors(mol, atoms=("N", "C"))
    assert cis_peptide_bonds(mol, res, partial) == []


def test_centroid_distance_and_digest():
    mol = _mol()
    near = _anchors(mol)
    far = _anchors(mol, shift=(150.0, 0.0, 0.0))
    assert anchors_centroid_distance(far) > anchors_centroid_distance(near) + 100
    assert anchors_centroid_distance({}) == 0.0
    bm, _ = template_bounds(mol, near)
    assert bounds_digest(bm) == bounds_digest(bm.copy()) and bounds_digest(None) is None
    far_bm, _ = template_bounds(mol, far)
    assert bounds_digest(far_bm) == bounds_digest(bm)   # distances do not depend on the frame

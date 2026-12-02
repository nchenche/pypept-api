"""Post-embedding stereo check (plan §4.8, used by mode B since PR 6)."""

from __future__ import annotations

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

from app.lib.embedding.validate import graph_stereo, stereo_mismatches

PEPTIDE = "N[C@@H](C)C(=O)N[C@@H](CC(C)C)C(=O)N[C@H](C)C(=O)O"   # L-Ala, L-Leu, D-Ala


def _embedded():
    mol = Chem.AddHs(Chem.MolFromSmiles(PEPTIDE))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    return mol


def test_graph_stereo_ignores_coordinates():
    mol = _embedded()
    ref = graph_stereo(mol)
    assert len(ref) == 3 and set(ref.values()) <= {"R", "S"}
    assert graph_stereo(Chem.AddHs(Chem.MolFromSmiles(PEPTIDE))) == ref


def test_correct_embedding_has_no_mismatch_and_mirror_image_has_all():
    mol = _embedded()
    ref = graph_stereo(mol)
    assert stereo_mismatches(mol, ref) == []

    conf = mol.GetConformer()
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, Point3D(-p.x, p.y, p.z))
    wrong = stereo_mismatches(mol, ref)
    assert {w["atom"] for w in wrong} == set(ref)
    assert all(w["found"] != w["expected"] for w in wrong)
    # The input molecule keeps its graph stereo.
    assert graph_stereo(mol) == ref


def test_conformer_selection_and_empty_reference():
    mol = Chem.AddHs(Chem.MolFromSmiles(PEPTIDE))
    ids = list(AllChem.EmbedMultipleConfs(mol, 2, randomSeed=3))
    ref = graph_stereo(mol)
    assert all(stereo_mismatches(mol, ref, cid) == [] for cid in ids)
    assert stereo_mismatches(mol, {}) == []

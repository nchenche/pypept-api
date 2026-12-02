"""Secondary-structure presetting (`preset_backbone_dihedrals`) on the starting conformer.

The BILN molecule from pypeptdb carries a flat 2D depiction conformer (z = 0). Setting
dihedrals on it gives anchors with depiction geometry (bonds ~1.5 Å, N-CA-C ~120°), which the
coordMap then imposes on the embedding. The preset must start from a real 3D conformer.
"""
import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdDepictor
from rdkit.Chem import rdMolTransforms as T

from app.lib.conformer import preset_backbone_dihedrals
from app.lib.embedding.failures import EmbedLog

TRI_ALA = "N[C@@H](C)C(=O)N[C@@H](C)C(=O)N[C@@H](C)C(=O)O"
TETRA_ALA = "N[C@@H](C)C(=O)N[C@@H](C)C(=O)N[C@@H](C)C(=O)N[C@@H](C)C(=O)O"


def _backbone(mol):
    res_patt = Chem.MolFromSmarts("[N:1]-[C:2]-[C:3](=[O:4])")
    seen, bb = set(), []
    for n, ca, c, o in mol.GetSubstructMatches(res_patt):
        if mol.GetAtomWithIdx(ca).GetDegree() < 2 or ca in seen:
            continue
        # keep only alpha carbons (sp3, bonded to N and to a carbonyl C)
        if mol.GetAtomWithIdx(ca).GetHybridization() != Chem.HybridizationType.SP3:
            continue
        seen.add(ca)
        bb.append({"N": n, "CA": ca, "C": c, "O": o, "chirality": "L"})
    bb.sort(key=lambda r: r["N"])
    return bb


def _calls(log):
    return [e for e in log.entries if e.get("type") == "embed_call"]


def _mol_with_2d_conformer(smiles):
    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(mol)
    mol = Chem.AddHs(mol)  # hydrogens at the origin, as in generate_conformer
    assert mol.GetNumConformers() == 1 and not mol.GetConformer().Is3D()
    return mol


def _angle(pos, a, b, c):
    u, v = pos[a] - pos[b], pos[c] - pos[b]
    return float(np.degrees(np.arccos(np.dot(u, v) / np.linalg.norm(u) / np.linalg.norm(v))))


def test_flat_2d_conformer_is_replaced_by_a_3d_one():
    mol = _mol_with_2d_conformer(TETRA_ALA)
    bb = _backbone(mol)
    assert len(bb) == 4
    log = EmbedLog()

    preset_backbone_dihedrals(mol, bb, "HHHH", embed_log=log)

    assert mol.GetNumConformers() == 1
    pos = mol.GetConformer().GetPositions()
    assert np.ptp(pos[:, 2]) > 0.5, "conformer is still flat"
    # tetrahedral alpha carbons, not the depiction's 120°
    for r in bb:
        assert 100.0 < _angle(pos, r["N"], r["CA"], r["C"]) < 118.0
    # helix angles were applied on the new conformer
    conf = mol.GetConformer()
    for i in (1, 2):
        phi = T.GetDihedralDeg(conf, bb[i - 1]["C"], bb[i]["N"], bb[i]["CA"], bb[i]["C"])
        psi = T.GetDihedralDeg(conf, bb[i]["N"], bb[i]["CA"], bb[i]["C"], bb[i + 1]["N"])
        assert phi == pytest.approx(-57.0, abs=0.5)
        assert psi == pytest.approx(-47.0, abs=0.5)
    # the replacement is visible in the job log, with its pregeneration call
    codes = [e.get("code") for e in log.entries if e.get("type") == "notice"]
    assert "ss_preset_flat_conformer" in codes
    assert any(c.get("stage") == "ss_preset" for c in _calls(log))


def test_existing_3d_conformer_is_kept():
    mol = Chem.AddHs(Chem.MolFromSmiles(TRI_ALA))
    assert AllChem.EmbedMolecule(mol, randomSeed=11) == 0
    bb = _backbone(mol)
    before = mol.GetConformer().GetPositions().copy()
    log = EmbedLog()

    preset_backbone_dihedrals(mol, bb, "---", embed_log=log)  # coil: no dihedral but ω

    after = mol.GetConformer().GetPositions()
    # no pregeneration: the same conformer is used (only ω may move atoms)
    assert not any(c.get("stage") == "ss_preset" for c in _calls(log))
    assert not [e for e in log.entries if e.get("code") == "ss_preset_flat_conformer"]
    ca = [r["CA"] for r in bb]
    assert np.allclose(before[ca[0]], after[ca[0]])


def test_missing_conformer_still_pregenerates():
    mol = Chem.AddHs(Chem.MolFromSmiles(TRI_ALA))
    bb = _backbone(mol)
    log = EmbedLog()

    preset_backbone_dihedrals(mol, bb, "EEE", embed_log=log)

    assert mol.GetNumConformers() == 1 and np.ptp(mol.GetConformer().GetPositions()[:, 2]) > 0.5
    assert any(c.get("stage") == "ss_preset" for c in _calls(log))
    assert not [e for e in log.entries if e.get("code") == "ss_preset_flat_conformer"]

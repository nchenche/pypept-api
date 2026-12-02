"""Global restrained embedding (mode B) through the real template service (plan §5, PR 6).

Needs the local `pepedit` monomer library (MongoDB); skipped otherwise.
"""

from __future__ import annotations

import random

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from rdkit.Geometry import Point3D

from app.lib.embedding.failures import EmbedLog
from app.lib.embedding.options import auto_timeout_s

BILN = "A-K-L-P-E-A-L-K"
PRO_POS = 4


@pytest.fixture(scope="module")
def designed():
    try:
        from app.lib.conformer import get_backbones, get_molecule

        rd_mol, pp_mol, _seq = get_molecule(BILN)
    except Exception as exc:  # noqa: BLE001
        pytest.skip(f"monomer library unavailable: {exc}")
    return rd_mol, get_backbones(molecule=pp_mol)[0]


def _template(designed, *, cis: bool, shift=150.0):
    """PDB text of an embedded copy of the design, far from the origin, X-Pro cis or trans."""
    from app.services.structures import _chains_from_pdb

    rd_mol, backbone = designed
    mol = Chem.AddHs(rd_mol, addResidueInfo=True)
    assert AllChem.EmbedMolecule(mol, randomSeed=5) == 0
    prev, pro = backbone[PRO_POS - 2], backbone[PRO_POS - 1]
    omega = (prev["CA"], prev["C"], pro["N"], pro["CA"])
    conf = mol.GetConformer()
    rdMolTransforms.SetDihedralDeg(conf, *omega, 0.0 if cis else 180.0)
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, Point3D(p.x + shift, p.y + shift, p.z + shift))
    pdb_text = Chem.MolToPDBBlock(Chem.RemoveHs(mol))
    return pdb_text, _chains_from_pdb(pdb_text)


def _run(monkeypatch, template, embedding_options=None, seed=3):
    """Template job in mode B (local rebuild is the default since PR 13, decision Q26)."""
    from app.services import pypept_service

    embedding_options = dict(embedding_options or {})
    embedding_options["template"] = {"template_mode": "global_restrained", **embedding_options.get("template", {})}

    pdb_text, chains = template
    monkeypatch.setattr(pypept_service, "get_template_chains", lambda tid: (pdb_text, chains, {"_id": tid}))
    random.seed(seed)
    log, report = EmbedLog(), {}
    ok, mol = pypept_service.generate_conformer_from_template(
        biln=BILN, template_id="t", is_protonated=False, no_hydrogens=False,
        scaffold_mappings=[{"enabled": True, "chain_id": "A", "start": 1, "end": 8, "offset": 0,
                            "manual_masks": [], "seq_idx": 0}],
        embedding_options=embedding_options, embed_log=log, report=report,
    )
    return ok, mol, log, report


def _notices(log, code):
    return [e for e in log.entries if e.get("type") == "notice" and e.get("code") == code]


def _backbone_pairs(mol, template_pdb):
    ref = {}
    for line in template_pdb.splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[12:16].strip() in ("N", "CA", "C", "O"):
            ref[(int(line[22:26]), line[12:16].strip())] = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    pos = mol.GetConformer().GetPositions()
    out, tpl = [], []
    for atom in mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        key = (info.GetResidueNumber(), info.GetName().strip()) if info else None
        if key in ref:
            out.append(pos[atom.GetIdx()])
            tpl.append(ref[key])
    return np.array(out), np.array(tpl)


def _backbone_rmsd(mol, template_pdb):
    """RMSD of backbone N/CA/C/O to the template, matched by residue number and atom name."""
    out, tpl = _backbone_pairs(mol, template_pdb)
    return float(np.sqrt(np.mean(np.sum((out - tpl) ** 2, axis=1))))


def _distance_deviation(mol, template_pdb):
    out, tpl = _backbone_pairs(mol, template_pdb)
    d_out = np.linalg.norm(out[:, None] - out[None], axis=-1)
    d_tpl = np.linalg.norm(tpl[:, None] - tpl[None], axis=-1)
    return float(np.abs(d_out - d_tpl)[np.triu_indices(len(out), 1)].mean())


def test_far_template_embeds_with_template_bounds_and_auto_timeout(monkeypatch, designed):
    template = _template(designed, cis=False)
    ok, mol, log, report = _run(monkeypatch, template)
    assert ok and mol is not None

    pre = report["preflight"]
    assert pre["force_trans_amides"] is True and pre["cis_bonds"] == []
    assert pre["n_conflicts"] == pre["n_hbond_conflicts"] + pre["n_geometry_conflicts"] + pre["n_bond_length_conflicts"]
    assert pre["max_geometry_violation"] < 0.3   # a template made from the design itself has no real conflict
    assert pre["template_distance_from_origin"] > 200
    assert [e for e in log.entries if e.get("type") == "preflight"]

    timeout = _notices(log, "timeout_resolved")[0]["details"]
    assert timeout["automatic"] and timeout["timeout_s"] == auto_timeout_s(timeout["n_atoms"])
    bounds = _notices(log, "template_bounds")[0]["details"]
    assert bounds["smoothing_ok"] and bounds["tolerance"] is None

    calls = [e for e in log.entries if e["type"] == "embed_call"]
    assert calls[0]["timeout_s"] == timeout["timeout_s"] and calls[0]["max_iterations"] == 200
    assert calls[0]["anchors_used"] == calls[0]["anchors_total"] == 32
    assert _backbone_rmsd(mol, template[0]) < 0.05
    from app.lib.embedding.validate import graph_stereo, stereo_mismatches

    assert stereo_mismatches(mol, graph_stereo(mol)) == []


def test_cis_template_keeps_cis_amides_and_skips_bounds(monkeypatch, designed):
    template = _template(designed, cis=True)
    ok, mol, log, report = _run(monkeypatch, template)
    assert ok
    pre = report["preflight"]
    assert pre["force_trans_amides"] is False and len(pre["cis_bonds"]) == 1
    assert _notices(log, "template_bounds_skipped")
    assert _backbone_rmsd(mol, template[0]) < 0.05


def test_bounds_tolerance_mode_embeds_without_coord_map(monkeypatch, designed):
    template = _template(designed, cis=False)
    ok, mol, log, _ = _run(monkeypatch, template, {"template": {"restraint_mode": "bounds_tolerance"}})
    assert ok
    assert _notices(log, "template_bounds")[0]["details"]["tolerance"] == pytest.approx(0.3)
    calls = [e for e in log.entries if e["type"] == "embed_call"]
    assert calls[0]["anchors_used"] is None
    # Distances are honoured on average, but distance bounds are soft and mirror-symmetric:
    # the fold is much less faithful than with a coordMap (plan §5, finding §1.3 #19).
    mean_dev, rmsd = _distance_deviation(mol, template[0]), _backbone_rmsd(mol, template[0])
    assert mean_dev < 0.25 and rmsd < 2.0


def test_mapping_report_includes_preflight(monkeypatch, designed):
    from app.services import pypept_service

    pdb_text, chains = _template(designed, cis=True)
    monkeypatch.setattr(pypept_service, "get_template_chains", lambda tid: (pdb_text, chains, {"_id": tid}))
    mapping = [{"enabled": True, "chain_id": "A", "start": 1, "end": 8, "offset": 0, "manual_masks": [], "seq_idx": 0}]
    report = pypept_service.template_mapping_report(BILN, "t", mapping)
    assert report["preflight"]["anchors"] == 32 and len(report["preflight"]["cis_bonds"]) == 1
    forced = pypept_service.template_mapping_report(
        BILN, "t", mapping, embedding_options={"embedding": {"force_trans_amides": "true"}})
    assert forced["preflight"]["cis_template_vs_forced_trans"] is True
    assert "preflight" not in pypept_service.template_mapping_report(BILN, "t", mapping, include_preflight=False)

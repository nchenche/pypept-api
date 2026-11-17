"""Local rebuild (mode A, plan §4.1, PR 8): the pipeline loop and its wiring in template jobs.

The end-to-end cases go through ``generate_conformer_from_template`` with a template embedded
from the design itself; they need the local `pepedit` monomer library and are skipped without it.
"""

from __future__ import annotations

import random
import time
from functools import lru_cache

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from app.lib.embedding.failures import EmbedLog
from app.lib.embedding.modes import local_rebuild as mode_a
from app.lib.embedding.modes.local_rebuild import (
    FragmentRebuildError,
    RebuildPlanError,
    add_hydrogens_like,
    heavy_atom_frame,
    run_local_rebuild,
)
from app.lib.embedding.options import resolve_options
from app.lib.embedding.rebuild_plan import RebuildPlan
from app.lib.embedding.validate import graph_stereo, stereo_mismatches
from app.services.embedding_options_service import template_job_mode

OPT_IN = {"template": {"template_mode": "local_rebuild"}}


# --------------------------------------------------------------------------
# Units (no Mongo)
# --------------------------------------------------------------------------

def test_local_rebuild_is_opt_in():
    assert template_job_mode(resolve_options(None, mode="global_restrained")) == "global_restrained"
    assert template_job_mode(resolve_options({"preset": "thorough"}, mode="global_restrained")) == "global_restrained"
    assert template_job_mode(resolve_options(OPT_IN, mode="global_restrained")) == "local_rebuild"
    explicit_b = {"template": {"template_mode": "global_restrained"}}
    assert template_job_mode(resolve_options(explicit_b, mode="global_restrained")) == "global_restrained"


def test_heavy_frame_keeps_indices_and_hydrogens_come_back_on_their_parent():
    mol = Chem.AddHs(Chem.MolFromSequence("AKDF"), addResidueInfo=True)
    assert AllChem.EmbedMolecule(mol, randomSeed=2) == 0
    heavy = heavy_atom_frame(mol)
    assert heavy.GetNumConformers() == 0
    for i in range(heavy.GetNumAtoms()):
        assert heavy.GetAtomWithIdx(i).GetSymbol() == mol.GetAtomWithIdx(i).GetSymbol()
    conf = Chem.Conformer(heavy.GetNumAtoms())
    for i in range(heavy.GetNumAtoms()):
        conf.SetAtomPosition(i, mol.GetConformer().GetAtomPosition(i))
    heavy.AddConformer(conf, assignId=True)
    out = add_hydrogens_like(mol, heavy)
    assert out.GetNumAtoms() == mol.GetNumAtoms()
    pos = out.GetConformer().GetPositions()
    for atom in out.GetAtoms():
        assert atom.GetPDBResidueInfo().GetName() == mol.GetAtomWithIdx(atom.GetIdx()).GetPDBResidueInfo().GetName()
        if atom.GetAtomicNum() == 1:
            parent = atom.GetNeighbors()[0].GetIdx()
            assert 0.9 < np.linalg.norm(pos[atom.GetIdx()] - pos[parent]) < 1.15
        else:
            assert np.allclose(pos[atom.GetIdx()], mol.GetConformer().GetPositions()[atom.GetIdx()])


def test_heavy_frame_rejects_interleaved_hydrogens():
    mol = Chem.MolFromSmiles("[H]OC([H])([H])C", sanitize=False)
    Chem.SanitizeMol(mol)
    with pytest.raises(ValueError):
        heavy_atom_frame(mol)


def _plan(**kw) -> RebuildPlan:
    base = dict(mode="local_rebuild", requested_mode="local_rebuild", route_reasons=[], units=[], fragments=[],
                crosslinks=[], circular_chains=[], rebuild_fraction=0.0, max_rebuild_fraction=0.6, flank_size=2,
                anchor_atom_set="backbone")
    return RebuildPlan(**{**base, **kw})


def test_blocking_plan_raises_rebuild_plan_error():
    plan = _plan(errors=[{"code": "crosslink_incompatible_with_template", "message": "too far apart"}])
    with pytest.raises(RebuildPlanError) as exc:
        run_local_rebuild(Chem.AddHs(Chem.MolFromSequence("AC")), plan,
                          resolve_options(OPT_IN, mode="local_rebuild"), force_trans_amides=True)
    assert exc.value.reason == "crosslink_incompatible_with_template" and "too far apart" in str(exc.value)


def test_plan_routed_elsewhere_is_rejected():
    with pytest.raises(ValueError):
        run_local_rebuild(Chem.AddHs(Chem.MolFromSequence("AC")), _plan(mode="global_restrained"),
                          resolve_options(OPT_IN, mode="local_rebuild"), force_trans_amides=True)


# --------------------------------------------------------------------------
# Through the template service, with the monomer library
# --------------------------------------------------------------------------

TEMPLATE = "A-K-L-A-E-A-L-K-A-F-E-K"       # 12-mer; residue 6 (A6) is the edited one
MUTANT = "A-K-L-A-E-F-L-K-A-F-E-K"


@pytest.fixture(scope="module")
def library():
    try:
        from app.lib.conformer import get_molecule

        get_molecule("A-A")
    except Exception as exc:  # noqa: BLE001
        pytest.skip(f"monomer library unavailable: {exc}")


@lru_cache(maxsize=None)
def _self_template(biln: str, seed: int = 11):
    from app.lib.conformer import get_molecule
    from app.services.structures import _chains_from_pdb

    rd_mol, _pp, _seq = get_molecule(biln)
    mol = Chem.AddHs(rd_mol, addResidueInfo=True)
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    pdb = Chem.MolToPDBBlock(Chem.RemoveHs(mol))
    return pdb, _chains_from_pdb(pdb)


def _run(monkeypatch, biln, options=None, *, template=TEMPLATE, seed=1, no_hydrogens=False):
    from app.services import pypept_service

    pdb, chains = _self_template(template)
    monkeypatch.setattr(pypept_service, "get_template_chains", lambda tid: (pdb, chains, {"_id": tid}))
    random.seed(seed)
    log, report, events = EmbedLog(), {}, []
    t0 = time.monotonic()
    ok, mol = pypept_service.generate_conformer_from_template(
        biln=biln, template_id="t", is_protonated=True, no_hydrogens=no_hydrogens,
        scaffold_mappings=[{"enabled": True, "chain_id": "A", "start": 1, "end": chains[0]["length"],
                            "offset": 0, "manual_masks": [], "seq_idx": 0}],
        embedding_options=options, embed_log=log, report=report, progress_callback=events.append,
    )
    return ok, mol, log, report, events, time.monotonic() - t0


def _template_xyz(pdb):
    out = {}
    for ln in pdb.splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            out[(int(ln[22:26]), ln[12:16].strip())] = np.array(
                [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    return out


def _kept_deviation(mol, pdb, *, skip_residues=()):
    ref = _template_xyz(pdb)
    pos = mol.GetConformer().GetPositions()
    dev = []
    for atom in mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        key = (info.GetResidueNumber(), info.GetName().strip())
        if atom.GetAtomicNum() > 1 and key in ref and key[0] not in skip_residues:
            dev.append(np.linalg.norm(pos[atom.GetIdx()] - ref[key]))
    return np.array(dev)


def _entries(log, kind, code=None):
    return [e for e in log.entries if e.get("type") == kind and (code is None or e.get("code") == code)]


def test_ala_to_phe_rebuilds_one_fragment_and_keeps_the_rest(library, monkeypatch):
    ok, mol, log, report, events, elapsed_a = _run(monkeypatch, MUTANT, OPT_IN)
    assert ok and mol is not None
    assert report["pipeline_mode"] == "local_rebuild" and log.header["mode"] == "local_rebuild"
    plan = report["rebuild_plan"]
    assert plan["mode"] == "local_rebuild" and [f["targets"] for f in plan["fragments"]] == [["F6"]]

    # Kept atoms (all residues but F6, plus the anchored F6 backbone) sit exactly on the template.
    dev = _kept_deviation(mol, _self_template(TEMPLATE)[0], skip_residues=(6,))
    assert len(dev) > 80 and dev.max() < 0.3
    backbone = _kept_deviation(mol, "\n".join(
        ln for ln in _self_template(TEMPLATE)[0].splitlines()
        if ln[22:26].strip() == "6" and ln[12:16].strip() in ("N", "CA", "C", "O")))
    assert len(backbone) == 4 and backbone.max() < 1e-3

    assert stereo_mismatches(mol, graph_stereo(mol)) == []
    assert any(a.GetAtomicNum() == 1 for a in mol.GetAtoms())

    calls = _entries(log, "embed_call")
    assert calls and all(c["stage"] == "fragment" and c["fragment_id"] == "F1" and c["mode"] == "local_rebuild"
                         for c in calls)
    assert calls[0]["residue_range"] == ["A4", "K8"]
    result, = _entries(log, "fragment_result")
    assert result["targets"] == ["F6"] and result["chosen"]["anchor_rmsd"] < 0.5
    assert result["grafted_atoms"] == 7                      # the Phe side chain
    assert report["local_rebuild"]["fragments"][0]["fragment_id"] == "F1"
    assert _entries(log, "notice", "local_rebuild_done")
    assert any(e.get("pipeline_mode") == "local_rebuild" for e in events)

    # Runtime: much lower than the global restrained mode on the same job.
    ok_b, _mol_b, _log_b, report_b, _ev, elapsed_b = _run(monkeypatch, MUTANT)
    assert ok_b and report_b["pipeline_mode"] == "global_restrained" and "rebuild_plan" not in report_b
    assert elapsed_a < elapsed_b


def test_unchanged_design_keeps_every_atom(library, monkeypatch):
    ok, mol, log, report, _ev, _t = _run(monkeypatch, TEMPLATE, OPT_IN, no_hydrogens=True)
    assert ok and report["pipeline_mode"] == "local_rebuild"
    assert report["rebuild_plan"]["fragments"] == [] and not _entries(log, "embed_call")
    dev = _kept_deviation(mol, _self_template(TEMPLATE)[0])
    assert len(dev) == mol.GetNumAtoms() and dev.max() < 1e-3


@pytest.mark.parametrize("anchor_atom_set", ["backbone", "backbone_cb", "flank_heavy"])
def test_fragment_anchors_follow_the_anchor_set(library, monkeypatch, anchor_atom_set):
    ok, _mol, log, report, _ev, _t = _run(
        monkeypatch, MUTANT, {"template": {"template_mode": "local_rebuild", "anchor_atom_set": anchor_atom_set}})
    assert ok
    frag_plan, = report["rebuild_plan"]["fragments"]
    result, = _entries(log, "fragment_result")
    assert result["anchors"] == frag_plan["n_anchors"]
    # The edited residue's backbone is anchored (unchanged backbone class), never its side chain.
    assert "F6:CA" in frag_plan["anchors"] and "F6:CB" not in frag_plan["anchors"]
    assert ("E5:CB" in frag_plan["anchors"]) is (anchor_atom_set != "backbone")
    assert ("E5:CD" in frag_plan["anchors"]) is (anchor_atom_set == "flank_heavy")


def test_plan_routing_falls_back_to_global_restrained(library, monkeypatch):
    options = {"template": {"template_mode": "local_rebuild", "max_rebuild_fraction": 0.0}}
    ok, mol, log, report, _ev, _t = _run(monkeypatch, MUTANT, options)
    assert ok and mol is not None
    assert report["pipeline_mode"] == "global_restrained"
    assert report["rebuild_plan"]["route_reasons"] == ["rebuild_fraction_above_max"]
    assert log.summary()["fallbacks"] == [
        {"from": "local_rebuild", "to": "global_restrained", "reason": "rebuild_plan_routing"}]
    assert _entries(log, "notice", "fallback_options")[0]["details"]["mode"] == "global_restrained"
    assert {c["mode"] for c in _entries(log, "embed_call")} == {"global_restrained"}
    assert not _entries(log, "notice", "fallback_unavailable")


def _failing_embed(monkeypatch):
    monkeypatch.setattr(mode_a, "run_embed_call", lambda *a, **k: [])


def test_fragment_failure_fails_the_job_by_default(library, monkeypatch):
    _failing_embed(monkeypatch)
    with pytest.raises(FragmentRebuildError) as exc:
        _run(monkeypatch, MUTANT, OPT_IN)
    assert exc.value.fragment_id == "F1" and exc.value.reason == "embedding_failed"
    assert "F1" in str(exc.value)


def test_fragment_failure_with_fallback_global_runs_mode_b(library, monkeypatch):
    _failing_embed(monkeypatch)
    options = {"template": {"template_mode": "local_rebuild", "on_fragment_failure": "fallback_global",
                            "fragment_attempts": 2}}
    ok, mol, log, report, _ev, _t = _run(monkeypatch, MUTANT, options)
    assert ok and mol is not None and report["pipeline_mode"] == "global_restrained"
    failure, = _entries(log, "fragment_failure")
    assert failure["fragment_id"] == "F1" and failure["reason"] == "embedding_failed"
    assert failure["details"]["attempts"] == 2
    assert log.summary()["fallbacks"] == [
        {"from": "local_rebuild", "to": "global_restrained", "reason": "fragment_failure"}]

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
from app.services.embedding_options_service import ENDPOINT_MODES, template_job_mode

OPT_IN = {"template": {"template_mode": "local_rebuild"}}
MODE_B = {"template": {"template_mode": "global_restrained"}}


# --------------------------------------------------------------------------
# Units (no Mongo)
# --------------------------------------------------------------------------

def test_local_rebuild_is_the_template_default():
    # Decision Q26 (PR 13): mode A unless the client asks for mode B.
    assert template_job_mode(resolve_options(None, mode="global_restrained")) == "local_rebuild"
    assert template_job_mode(resolve_options({"preset": "thorough"}, mode="global_restrained")) == "local_rebuild"
    assert ENDPOINT_MODES["generate_3d_from_template"] == "local_rebuild"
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


def _run(monkeypatch, biln, options=None, *, template=TEMPLATE, seed=1, no_hydrogens=False, end=None):
    from app.services import pypept_service

    pdb, chains = _self_template(template)
    monkeypatch.setattr(pypept_service, "get_template_chains", lambda tid: (pdb, chains, {"_id": tid}))
    random.seed(seed)
    log, report, events = EmbedLog(), {}, []
    t0 = time.monotonic()
    ok, mol = pypept_service.generate_conformer_from_template(
        biln=biln, template_id="t", is_protonated=True, no_hydrogens=no_hydrogens,
        scaffold_mappings=[{"enabled": True, "chain_id": "A", "start": 1, "end": end or chains[0]["length"],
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
    ok, mol, log, report, events, _elapsed = _run(monkeypatch, MUTANT, OPT_IN)
    assert ok and mol is not None
    assert report["pipeline_mode"] == "local_rebuild" and log.header["mode"] == "local_rebuild"
    plan = report["rebuild_plan"]
    assert plan["mode"] == "local_rebuild" and [f["targets"] for f in plan["fragments"]] == [["F6"]]

    # Kept atoms (all residues but F6, plus the anchored F6 backbone and the CB matched on the
    # template Ala) stay on the template, within the restraint tolerance of the final minimisation
    # (0.3 Å flat bottom).
    dev = _kept_deviation(mol, _self_template(TEMPLATE)[0], skip_residues=(6,))
    assert len(dev) > 80 and np.sqrt((dev ** 2).mean()) < 0.3 and dev.max() < 0.3 + 0.1
    backbone = _kept_deviation(mol, "\n".join(
        ln for ln in _self_template(TEMPLATE)[0].splitlines()
        if ln[22:26].strip() == "6" and ln[12:16].strip() in ("N", "CA", "C", "O", "CB")))
    assert len(backbone) == 5 and backbone.max() < 0.3 + 0.1

    assert stereo_mismatches(mol, graph_stereo(mol)) == []
    assert any(a.GetAtomicNum() == 1 for a in mol.GetAtoms())

    calls = _entries(log, "embed_call")
    assert calls and all(c["stage"] == "fragment" and c["fragment_id"] == "F1" and c["mode"] == "local_rebuild"
                         for c in calls)
    assert calls[0]["residue_range"] == ["A4", "K8"]
    result, = _entries(log, "fragment_result")
    assert result["targets"] == ["F6"] and result["chosen"]["anchor_rmsd"] < 0.5
    assert result["grafted_atoms"] == 6                      # the Phe side chain beyond the template CB
    assert result["chosen"]["energy"] is not None and result["context_force_field"] == "MMFF94"
    assert report["local_rebuild"]["fragments"][0]["fragment_id"] == "F1"
    assert _entries(log, "notice", "local_rebuild_done")
    assert any(e.get("pipeline_mode") == "local_rebuild" for e in events)

    # Restrained minimisation, then every check recorded in the log and in the report.
    mini, = _entries(log, "minimization")
    assert mini["force_field"] == "MMFF94" and mini["energy_after"] < mini["energy_before"]
    validation, = _entries(log, "validation")
    assert validation["scope"] == "final" and validation["passed"]
    assert [c["name"] for c in validation["checks"]] == ["stereo", "omega", "clashes", "template_rmsd"]
    assert report["validation"]["passed"] and report["validation"]["checks"] == validation["checks"]
    assert report["local_rebuild"]["validation_passed"] and "warnings" not in report
    omega = next(c for c in validation["checks"] if c["name"] == "omega")
    assert omega["details"]["measured"] == 11
    assert {"minimization", "validation"} <= {e.get("stage") for e in events}

    # Runtime: the rebuild itself is much faster than the global restrained mode on the same job
    # (mode B has no minimisation; on a 12-mer A's final minimisation alone costs ~1.7 s).
    ok_a, *_rest, elapsed_a = _run(monkeypatch, MUTANT, {**OPT_IN, "minimization": {"enabled": False}})
    ok_b, _mol_b, _log_b, report_b, _ev, elapsed_b = _run(monkeypatch, MUTANT, MODE_B)
    assert ok_a and ok_b and report_b["pipeline_mode"] == "global_restrained" and "rebuild_plan" not in report_b
    assert elapsed_a < elapsed_b


def test_unchanged_design_keeps_every_atom(library, monkeypatch):
    options = {"template": {"template_mode": "local_rebuild"}, "minimization": {"enabled": False}}
    ok, mol, log, report, _ev, _t = _run(monkeypatch, TEMPLATE, options, no_hydrogens=True)
    assert ok and report["pipeline_mode"] == "local_rebuild"
    assert report["rebuild_plan"]["fragments"] == [] and not _entries(log, "embed_call")
    dev = _kept_deviation(mol, _self_template(TEMPLATE)[0])
    assert len(dev) == mol.GetNumAtoms() and dev.max() < 1e-3
    mini, = _entries(log, "minimization")
    assert mini["skipped"] and mini["fallback_reason"] == "disabled"
    assert report["validation"]["passed"] and "warnings" not in report


def test_protonation_failure_falls_back_to_the_neutral_molecule(library, monkeypatch):
    # Regression: the template path used to raise UnboundLocalError after a failed protonation.
    from app.lib import hydrogens

    def _fail(*_a, **_k):
        raise ValueError("graph changed")

    monkeypatch.setattr(hydrogens, "protonate_romol_for_ph", _fail)
    options = {"template": {"template_mode": "local_rebuild"}, "minimization": {"enabled": False}}
    ok, mol, log, report, _ev, _t = _run(monkeypatch, TEMPLATE, options)
    assert ok and mol is not None
    assert not any(a.GetFormalCharge() for a in mol.GetAtoms())
    warning, = report["warnings"]
    assert warning["code"] == "protonation_failed" and "graph changed" in warning["message"]
    notice, = _entries(log, "notice", "protonation_failed")
    assert notice["details"]["ph_value"] == 7.4


def test_c_terminal_oxt_grafts_only_the_oxt(library, monkeypatch):
    # The design ends inside the template chain: F10 has an OXT the template residue lacks, and its
    # identical side chain stays on the template (keep-matching-atoms, template-viewer Q9).
    ok, mol, log, report, _ev, _t = _run(monkeypatch, "A-K-L-A-E-A-L-K-A-F", OPT_IN, end=10)
    assert ok and report["pipeline_mode"] == "local_rebuild"
    f10 = next(r for r in report["rebuild_plan"]["residues"] if r["label"] == "F10")
    assert f10["reasons"] == ["missing_atoms"] and f10["keep_matched"]
    result, = _entries(log, "fragment_result")
    assert result["targets"] == ["F10"] and result["grafted_atoms"] == 1
    side_chain = _kept_deviation(mol, "\n".join(
        ln for ln in _self_template(TEMPLATE)[0].splitlines()
        if ln[22:26].strip() == "10" and ln[12:16].strip() not in ("N", "CA", "C", "O")))
    assert len(side_chain) == 7 and side_chain.max() < 0.3 + 0.1
    assert report["validation"]["passed"]


def test_unchanged_design_is_minimised_within_the_restraint_tolerance(library, monkeypatch):
    ok, mol, log, report, _ev, _t = _run(monkeypatch, TEMPLATE, OPT_IN, no_hydrogens=True)
    assert ok and report["validation"]["passed"]
    dev = _kept_deviation(mol, _self_template(TEMPLATE)[0])
    assert len(dev) == mol.GetNumAtoms() and dev.max() < 0.3 + 0.1
    rmsd_check = next(c for c in report["validation"]["checks"] if c["name"] == "template_rmsd")
    assert rmsd_check["passed"] and rmsd_check["details"]["n_atoms"] == mol.GetNumAtoms()


@pytest.mark.parametrize("anchor_atom_set", ["backbone", "backbone_cb", "flank_heavy"])
def test_fragment_anchors_follow_the_anchor_set(library, monkeypatch, anchor_atom_set):
    ok, _mol, log, report, _ev, _t = _run(
        monkeypatch, MUTANT, {"template": {"template_mode": "local_rebuild", "anchor_atom_set": anchor_atom_set}})
    assert ok
    frag_plan, = report["rebuild_plan"]["fragments"]
    result, = _entries(log, "fragment_result")
    assert result["anchors"] == frag_plan["n_anchors"]
    # The edited residue's backbone is anchored (unchanged backbone class), and of its side chain only
    # the CB matched on the template Ala (keep-matching-atoms), whatever the anchor set.
    assert {"F6:CA", "F6:CB"} <= set(frag_plan["anchors"]) and "F6:CG" not in frag_plan["anchors"]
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


def test_empty_fragment_call_halves_the_conformers_of_the_next_attempt(library, monkeypatch):
    # Q27: RDKit drops every conformer of a call that times out; ask for fewer next time.
    real = mode_a.run_embed_call
    requested = []

    def flaky(mol, params, *, num_confs, **kw):
        requested.append(num_confs)
        return [] if len(requested) < 3 else real(mol, params, num_confs=num_confs, **kw)

    monkeypatch.setattr(mode_a, "run_embed_call", flaky)
    options = {"template": {"template_mode": "local_rebuild", "n_fragment_conformers": 10}}
    ok, mol, log, report, _ev, _t = _run(monkeypatch, MUTANT, options)
    assert ok and mol is not None and report["pipeline_mode"] == "local_rebuild"
    assert requested == [10, 5, 2]
    assert [(n["details"]["from_conformers"], n["details"]["to_conformers"])
            for n in _entries(log, "notice", "fragment_conformers_reduced")] == [(10, 5), (5, 2)]


def test_local_rebuild_embedding_defaults():
    # Q27: size-aware per-call timeout. PR 13: chirality checked after embedding, as in mode B.
    from app.lib.embedding.options import auto_timeout_s, effective_timeout_s, resolve_options

    emb = resolve_options(None, mode="local_rebuild").options.embedding
    assert emb.timeout_s is None and effective_timeout_s(emb, 400) == auto_timeout_s(400)
    assert emb.enforce_chirality is False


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


# --------------------------------------------------------------------------
# Validation outcome (§4.8) and the B -> A fallback (§5)
# --------------------------------------------------------------------------

def _failing_validation(monkeypatch, *, fail_rounds):
    """Replace the checks: an error on every atom for the first ``fail_rounds`` calls."""
    from app.lib.embedding.validate import CheckResult

    real = mode_a.validate_structure
    calls = []

    def fake(reference, mol3d, **kw):
        calls.append(1)
        checks = real(reference, mol3d, **kw)
        if len(calls) <= fail_rounds:
            checks[2] = CheckResult("clashes", False, "error", {"injected": True},
                                    atoms=list(range(mol3d.GetNumAtoms())))
        return checks

    monkeypatch.setattr(mode_a, "validate_structure", fake)
    return calls


def test_validation_error_retries_the_fragment_with_its_next_best_candidate(library, monkeypatch):
    calls = _failing_validation(monkeypatch, fail_rounds=1)
    ok, mol, log, report, _ev, _t = _run(monkeypatch, MUTANT, OPT_IN)
    assert ok and mol is not None and len(calls) == 2
    first, second = _entries(log, "validation")
    assert not first["passed"] and first["failing_fragments"] == ["F1"] and second["passed"]
    assert len(_entries(log, "minimization")) == 2
    retry, = _entries(log, "fragment_retry")
    assert retry["fragment_id"] == "F1" and retry["checks"] == ["clashes"]
    assert retry["chosen"]["conf_id"] != retry["previous"]["conf_id"]
    assert report["local_rebuild"]["retries"] == ["F1"] and report["local_rebuild"]["fragments"][0]["retried"]
    assert report["validation"]["passed"] and report["validation"]["round"] == 2


def test_validation_error_fails_the_job_by_default(library, monkeypatch):
    _failing_validation(monkeypatch, fail_rounds=99)
    with pytest.raises(FragmentRebuildError) as exc:
        _run(monkeypatch, MUTANT, OPT_IN)
    assert exc.value.reason == "validation_failed" and exc.value.fragment_id == "F1"
    assert "F1" in str(exc.value) and "clashes" in str(exc.value)
    assert exc.value.details["retries"] == ["F1"]


def test_validation_error_with_warn_returns_the_structure(library, monkeypatch):
    _failing_validation(monkeypatch, fail_rounds=99)
    options = {"template": {"template_mode": "local_rebuild", "on_fragment_failure": "warn"}}
    ok, mol, log, report, _ev, _t = _run(monkeypatch, MUTANT, options)
    assert ok and mol is not None and report["pipeline_mode"] == "local_rebuild"
    assert not report["validation"]["passed"]
    failed = [c["name"] for c in report["validation"]["checks"] if c["severity"] == "error"]
    assert failed == ["clashes"]
    warning, = report["warnings"]
    assert warning["code"] == "validation_failed" and warning["fragments"] == ["F1"]
    assert not _entries(log, "fragment_failure") and not log.summary()["fallbacks"]


def _failing_mode_b(monkeypatch):
    from app.services import pypept_service

    monkeypatch.setattr(pypept_service, "embed_with_iterative_coordmap", lambda *a, **k: [])


def test_mode_b_failure_falls_back_to_local_rebuild_when_requested(library, monkeypatch):
    _failing_mode_b(monkeypatch)
    options = {"template": {"template_mode": "global_restrained", "fallback_to_local_rebuild": True}}
    ok, mol, log, report, _ev, _t = _run(monkeypatch, MUTANT, options)
    assert ok and mol is not None
    assert log.header["mode"] == "global_restrained" and report["pipeline_mode"] == "local_rebuild"
    assert log.summary()["fallbacks"] == [
        {"from": "global_restrained", "to": "local_rebuild", "reason": "global_restrained_failed"}]
    assert _entries(log, "notice", "fallback_options")[0]["details"]["mode"] == "local_rebuild"
    assert {c["mode"] for c in _entries(log, "embed_call")} == {"local_rebuild"}
    assert report["validation"]["passed"]


def test_mode_b_failure_without_the_explicit_flag_fails(library, monkeypatch):
    _failing_mode_b(monkeypatch)
    ok, mol, log, report, _ev, _t = _run(monkeypatch, MUTANT, MODE_B)
    assert not ok and mol is None
    assert not log.summary()["fallbacks"] and "rebuild_plan" not in report
    skipped, = _entries(log, "notice", "fallback_skipped")
    assert skipped["details"] == {"to": "local_rebuild", "reason": "not_requested"}


def test_fallbacks_never_chain(library, monkeypatch):
    _failing_mode_b(monkeypatch)
    # B fails -> A, whose plan routes back to B: the job fails.
    options = {"template": {"template_mode": "global_restrained", "fallback_to_local_rebuild": True,
                            "max_rebuild_fraction": 0.0}}
    ok, _mol, log, _report, _ev, _t = _run(monkeypatch, MUTANT, options)
    assert not ok
    assert [f["to"] for f in log.summary()["fallbacks"]] == ["local_rebuild"]
    assert _entries(log, "notice", "fallback_not_chained")[0]["details"]["reason"] == "rebuild_plan_routing"

    # A fails -> B (fallback_global), B fails: no second A even with the flag set.
    _failing_embed(monkeypatch)
    options = {"template": {"template_mode": "local_rebuild", "on_fragment_failure": "fallback_global",
                            "fallback_to_local_rebuild": True, "fragment_attempts": 1}}
    ok, _mol, log, _report, _ev, _t = _run(monkeypatch, MUTANT, options)
    assert not ok
    assert [f["to"] for f in log.summary()["fallbacks"]] == ["global_restrained"]


def test_fragment_failure_after_mode_b_is_not_chained(library, monkeypatch):
    _failing_mode_b(monkeypatch)
    _failing_embed(monkeypatch)
    options = {"template": {"template_mode": "global_restrained", "fallback_to_local_rebuild": True,
                            "on_fragment_failure": "fallback_global", "fragment_attempts": 1}}
    with pytest.raises(FragmentRebuildError):
        _run(monkeypatch, MUTANT, options)


# --------------------------------------------------------------------------
# Template fit (template-viewer step 3, plan §2.3)
# --------------------------------------------------------------------------

def _fit_residue(fit, global_index):
    return next(r for r in fit["residues"] if r["global_index"] == global_index)


def test_template_fit_mode_a_matches_the_validation_rmsd(library, monkeypatch):
    ok, mol, log, report, _ev, _t = _run(monkeypatch, MUTANT, OPT_IN)
    assert ok
    fit = report["template_fit"]
    assert fit["pipeline_mode"] == "local_rebuild" and fit["n_residues"] == 12
    # The kept atoms are the set of validation.template_rmsd: same count, same RMSD.
    check = next(c for c in report["validation"]["checks"] if c["name"] == "template_rmsd")
    assert fit["kept"]["n"] == check["details"]["n_atoms"]
    assert fit["kept"]["rmsd"] == pytest.approx(check["details"]["rmsd"], abs=1e-3)
    assert fit["kept"]["max"] == pytest.approx(check["details"]["max_displacement"], abs=1e-3)

    # A6 -> F6: edited and rebuilt, backbone only (decision Q6); its fragment flanks are rebuilt.
    f6 = _fit_residue(fit, 5)
    assert f6["edited"] and f6["rebuilt"] and f6["side_chain"] is None and f6["backbone"]["n"] == 4
    assert f6["pdb"]["resnum"] == 6 and f6["pdb"]["resname"] == "PHE"
    assert {r["label"] for r in fit["residues"] if r["rebuilt"]} == {"A4", "E5", "F6", "L7", "K8"}
    assert fit["focus"]["n_residues"] == 5
    # Kept residues sit on the template within the restraint tolerance (0.3 Å flat bottom).
    k2 = _fit_residue(fit, 1)
    assert not k2["edited"] and not k2["rebuilt"] and k2["side_chain"]["n"] > 0 and k2["bin"] == "good"

    entry, = _entries(log, "template_fit")
    assert entry["backbone"] == fit["backbone"] and entry["worst_residues"]
    assert sum(entry["bins"].values()) == 12


def test_template_fit_mode_b_builds_the_plan_without_reporting_it(library, monkeypatch):
    ok, _mol, log, report, _ev, _t = _run(monkeypatch, MUTANT, MODE_B, no_hydrogens=True)
    assert ok and report["pipeline_mode"] == "global_restrained" and "rebuild_plan" not in report
    fit = report["template_fit"]
    assert fit["pipeline_mode"] == "global_restrained"
    assert not any(r["rebuilt"] for r in fit["residues"])
    f6 = _fit_residue(fit, 5)
    assert f6["edited"] and f6["side_chain"] is None
    assert fit["focus"]["n_residues"] == 1
    assert fit["backbone"]["n"] == 12 * 4 and fit["backbone"]["rmsd"] < 1.0
    assert _entries(log, "template_fit")


def test_template_fit_failure_does_not_fail_the_job(library, monkeypatch):
    from app.services import pypept_service

    def boom(*_a, **_k):
        raise RuntimeError("fit exploded")

    monkeypatch.setattr(pypept_service, "template_fit", boom)
    ok, mol, log, report, _ev, _t = _run(monkeypatch, MUTANT, OPT_IN)
    assert ok and mol is not None and "template_fit" not in report
    notice, = _entries(log, "notice", "template_fit_failed")
    assert notice["details"]["error"] == "fit exploded"

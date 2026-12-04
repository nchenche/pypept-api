"""`generate_conformer` with `embedding.ss_method = "ideal_segments"` (default since ss-constraints step 6).

Uses the live monomer library (`pepedit`), like `test_pypept_service_stereo_consistency.py`.
"""
import re

import pytest
from rdkit.Chem import rdMolTransforms as T

from app.lib import conformer as C
from app.lib.embedding.failures import EmbedLog
from app.lib.embedding.options import OptionsValidationError, resolve_options
from app.lib.embedding.validate import graph_stereo, stereo_mismatches
from app.services.pypept_service import generate_conformer

L10 = "A-E-L-K-R-L-E-A-P-Q"
L10_SS = "A-C(1,3)-L-K-R-L-C(1,3)-A-P-Q"
IDEAL = {"embedding": {"ss_method": "ideal_segments", "random_seed": 1}}


def _run(biln, ss, options=IDEAL):
    log = EmbedLog()
    ok, mol = generate_conformer(biln, [ss], no_hydrogens=False, embedding_options=options, embed_log=log)
    return ok, mol, log


def _stages(log):
    return [e.get("stage") for e in log.entries if e.get("type") == "embed_call"]


def _notices(log, code):
    return [e["details"] for e in log.entries if e.get("type") == "notice" and e.get("code") == code]


def _residues(label):
    start, end = map(int, re.fullmatch(r"[HE](\d+)-(\d+)", label).groups())
    return start - 1, end - 1


def _phi_psi_errors(mol, biln, ss, start, end):
    """|φ − target| for start+1..end and |ψ − target| for start..end−1 (targets defined by the segment).

    The delivered molecule is ordered by residue (hydrogen-handling step 2): build indices are
    mapped onto it by (chain, residue number, atom name).
    """
    built, pp, _ = C.get_molecule(biln)
    key = lambda a: (a.GetPDBResidueInfo().GetChainId(), a.GetPDBResidueInfo().GetResidueNumber(),  # noqa: E731
                     a.GetPDBResidueInfo().GetName().strip())
    delivered = {key(a): a.GetIdx() for a in mol.GetAtoms()}
    to_mol = {a.GetIdx(): delivered[key(a)] for a in built.GetAtoms()}
    bb = [{k: (to_mol[v] if k != "chirality" and isinstance(v, int) else v) for k, v in res.items()}
          for res in C.get_backbones(pp, add_chirality=True)[0]]
    conf = mol.GetConformer()
    errs = []
    for i in range(start, end + 1):
        phi_t, psi_t = C.get_phi_psi(ss[i], bb[i]["chirality"])
        if mol.GetBondBetweenAtoms(bb[i]["N"], bb[i]["CA"]).IsInRing():
            phi_t = -65.0
        if i > start:
            phi = T.GetDihedralDeg(conf, bb[i - 1]["C"], bb[i]["N"], bb[i]["CA"], bb[i]["C"])
            errs.append(abs((phi - phi_t + 180) % 360 - 180))
        if i < end:
            psi = T.GetDihedralDeg(conf, bb[i]["N"], bb[i]["CA"], bb[i]["C"], bb[i + 1]["N"])
            errs.append(abs((psi - psi_t + 180) % 360 - 180))
    return errs


def test_ss_options_defaults_and_validation():
    emb = resolve_options({}, mode="no_template").options.embedding
    assert (emb.ss_method, emb.ss_bounds_tolerance) == ("ideal_segments", 0.25)
    legacy = resolve_options({"embedding": {"ss_method": "legacy"}}, mode="no_template").options.embedding
    assert legacy.ss_method == "legacy"
    with pytest.raises(OptionsValidationError):
        resolve_options({"embedding": {"ss_method": "pregenerate"}}, mode="no_template")
    with pytest.raises(OptionsValidationError):
        resolve_options({"embedding": {"ss_bounds_tolerance": 0.0}}, mode="no_template")


@pytest.mark.parametrize("code", ["H", "E"])
def test_ideal_segments_without_pregeneration(code):
    ss = code * 10
    ok, mol, log = _run(L10, ss)
    assert ok
    assert "ss_preset" not in _stages(log) and _stages(log)
    (summary,) = _notices(log, "ss_segments")
    assert summary["kept"] == [{"chain": 0, "residues": f"{code}1-10"}]
    assert summary["coord_map"]["residues"] == f"{code}1-10"
    assert _notices(log, "ss_segment_dropped") == []
    assert stereo_mismatches(mol, graph_stereo(mol)) == []
    assert max(_phi_psi_errors(mol, L10, ss, 0, 9)) <= 5.0


def test_helix_inside_disulfide_loop_is_dropped_with_a_notice():
    ss = "-HHHHHHHH-"
    ok, mol, log = _run(L10_SS, ss)
    assert ok
    assert "ss_preset" not in _stages(log)
    assert _notices(log, "ss_segment_dropped") == [
        {"chain": 0, "ss": "H", "residues": "H2-6", "reason": "conflict"}
    ]
    (summary,) = _notices(log, "ss_segments")
    assert summary["dropped"] == 1
    assert [k["residues"] for k in summary["kept"]] == ["H7-9"]
    assert stereo_mismatches(mol, graph_stereo(mol)) == []
    start, end = _residues("H7-9")
    assert max(_phi_psi_errors(mol, L10_SS, ss, start, end)) <= 5.0


def test_no_kept_segment_falls_back_to_plain_embedding():
    ok, mol, log = _run(L10, "----------")
    assert ok
    assert _notices(log, "ss_no_segment_kept") == [{"dropped": 0}]
    assert "ss_preset" not in _stages(log)
    assert stereo_mismatches(mol, graph_stereo(mol)) == []


def test_ideal_segments_is_the_default_and_legacy_stays_selectable():
    ok, _, log = _run(L10, "H" * 10, options={"embedding": {"random_seed": 1}})
    assert ok
    assert "ss_preset" not in _stages(log)
    assert [n["method"] for n in _notices(log, "ss_segments")] == ["ideal_segments"]

    ok, _, log = _run(L10, "H" * 10, options={"embedding": {"ss_method": "legacy", "random_seed": 1}})
    assert ok
    assert "ss_preset" in _stages(log)
    assert _notices(log, "ss_segments") == []


# --- ss_quality report (step 4) --------------------------------------------------------------


def _quality_entries(log):
    return [e for e in log.entries if e.get("type") == "ss_quality"]


@pytest.mark.parametrize("method", ["ideal_segments", "legacy"])
def test_ss_quality_is_logged_and_reported(method):
    log, report = EmbedLog(), {}
    ok, _ = generate_conformer(
        L10, ["H" * 10], no_hydrogens=False, embed_log=log, report=report,
        embedding_options={"embedding": {"ss_method": method, "random_seed": 1}},
    )
    assert ok
    (entry,) = _quality_entries(log)
    q = report["ss_quality"]
    assert {k: v for k, v in entry.items() if k not in ("type", "seq", "ts")} == q
    assert q["method"] == method
    assert q["segments"] == [{"chain": 0, "residues": "H1-10"}]
    assert q["stereo_inverted"] == 0
    assert q["helix_hbonds"]["n"] == 6
    assert isinstance(q["heavy_clashes"], int) and q["phi_psi"]["n"] == 18
    if method == "ideal_segments":
        assert q["helix_hbonds"]["fraction_ok"] == 1.0 and q["phi_psi"]["max"] <= 5.0


def test_ss_quality_lists_dropped_segments():
    log, report = EmbedLog(), {}
    ok, _ = generate_conformer(L10_SS, ["-HHHHHHHH-"], no_hydrogens=False, embed_log=log, report=report,
                               embedding_options=IDEAL)
    assert ok
    q = report["ss_quality"]
    assert q["segments"] == [{"chain": 0, "residues": "H7-9"}]
    assert q["dropped"] == [{"chain": 0, "residues": "H2-6", "reason": "conflict"}]


def test_no_ss_quality_without_constraints():
    log, report = EmbedLog(), {}
    ok, _ = generate_conformer(L10, [], no_hydrogens=False, embed_log=log, report=report, embedding_options=IDEAL)
    assert ok
    assert _quality_entries(log) == [] and "ss_quality" not in report

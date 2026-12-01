"""`generate_conformer` with `embedding.ss_method = "ideal_segments"` (ss-constraints step 3).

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
    """|φ − target| for start+1..end and |ψ − target| for start..end−1 (targets defined by the segment)."""
    _, pp, _ = C.get_molecule(biln)
    bb = C.get_backbones(pp, add_chirality=True)[0]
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
    assert (emb.ss_method, emb.ss_bounds_tolerance) == ("legacy", 0.25)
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


def test_legacy_is_still_the_default():
    ok, _, log = _run(L10, "H" * 10, options={"embedding": {"random_seed": 1}})
    assert ok
    assert "ss_preset" in _stages(log)
    assert _notices(log, "ss_segments") == []

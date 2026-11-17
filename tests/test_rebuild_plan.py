"""Rebuild plan for local rebuild (plan §4.2–§4.5, §12, PR 7).

The window / merge / boundary / anchor logic is tested on synthetic residue units (no Mongo).
Classification, crosslinks and routing go through ``template_mapping_report`` with templates
embedded from the design itself; they need the local `pepedit` monomer library and are skipped
without it.
"""

from __future__ import annotations

import copy
from functools import lru_cache

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from app.lib.embedding.rebuild_plan import (
    CrosslinkInfo,
    FragmentSpec,
    ResidueAction,
    ResidueUnit,
    apply_new_crosslinks,
    assign_boundaries,
    build_windows,
    merge_windows,
    select_anchors,
)
from app.lib.embedding.template_model import TemplateResidue

ACTIONS = {"K": ResidueAction.KEEP, "S": ResidueAction.REBUILD_SIDECHAIN,
           "R": ResidueAction.REBUILD_FULL, "U": ResidueAction.UNMAPPED}


# --------------------------------------------------------------------------
# Synthetic units: residue g has atoms 10g (N), +1 CA, +2 C, +3 O, +4 CB, +5 CD (Pro), +6 CN (N-methyl)
# --------------------------------------------------------------------------

def _units(spec: str, *, chain: int = 0, start: int = 0, pro=(), nme=(), breaks=(),
           backbone_changed=()) -> list[ResidueUnit]:
    out = []
    for i, ch in enumerate(spec):
        g = start + i
        base = 10 * g
        names = {base: "N", base + 1: "CA", base + 2: "C", base + 3: "O", base + 4: "CB"}
        neighbours = [base + 1]
        if i in pro:
            names[base + 5] = "CD"
            neighbours.append(base + 5)
        if i in nme:
            names[base + 6] = "CN"
            neighbours.append(base + 6)
        action = ACTIONS[ch]
        all_xyz = {a: (float(a), 0.0, 0.0) for a in names}
        bb_xyz = {a: xyz for a, xyz in all_xyz.items() if names[a] in ("N", "CA", "C", "O")}
        unchanged = action in (ResidueAction.KEEP, ResidueAction.REBUILD_SIDECHAIN) or (
            action == ResidueAction.REBUILD_FULL and i not in backbone_changed)
        coords = all_xyz if action in (ResidueAction.KEEP, ResidueAction.REBUILD_SIDECHAIN) else (
            bb_xyz if unchanged else {})
        out.append(ResidueUnit(
            chain=chain, index=i, label=f"X{i + 1}", atom_indices=sorted(names),
            backbone={"N": base, "CA": base + 1, "C": base + 2, "O": base + 3},
            action=action, backbone_unchanged=unchanged, template_coords=coords, global_index=g,
            template=TemplateResidue("A", i + 1, "", "ALA", True, break_before=i in breaks),
            n_neighbours=neighbours, atom_names=names,
        ))
    return out


def _windows(units, k, circular=frozenset()):
    return merge_windows(build_windows(units, k, circular_chains=circular), units, circular_chains=circular)


def _res(spec: FragmentSpec):
    return list(spec.residue_indices)


@pytest.mark.parametrize("k, expected", [
    (0, [[4]]),
    (1, [[3, 4, 5]]),
    (2, [[2, 3, 4, 5, 6]]),
    (3, [[1, 2, 3, 4, 5, 6, 7]]),
])
def test_window_size_follows_flank(k, expected):
    units = _units("KKKKRKKKK")
    assert [_res(s) for s in _windows(units, k)] == expected


def test_windows_are_clipped_at_the_termini():
    units = _units("RKKKKKKKR")
    specs = _windows(units, 2)
    assert [_res(s) for s in specs] == [[0, 1, 2], [6, 7, 8]]


@pytest.mark.parametrize("spec, k, expected", [
    ("KKRKRKKKK", 0, [[2, 3, 4]]),            # one-residue gap: merged, the gap residue joins
    ("KKRRKKKKK", 0, [[2, 3]]),               # adjacent
    ("KKRKKRKKK", 0, [[2], [5]]),             # two-residue gap: kept apart
    ("KRKKKRKKK", 1, [[0, 1, 2, 3, 4, 5, 6]]),  # windows [0,2] and [4,6]: one-residue gap
    ("KRKKKKRKK", 1, [[0, 1, 2], [5, 6, 7]]),   # windows [0,2] and [5,7]: two-residue gap
])
def test_merge_on_overlap_or_single_gap_only(spec, k, expected):
    assert [_res(s) for s in _windows(_units(spec), k)] == expected


def test_merge_is_transitive():
    units = _units("KRKRKRKRKK")
    specs = _windows(units, 0)
    assert [_res(s) for s in specs] == [[1, 2, 3, 4, 5, 6, 7]]
    assert specs[0].target_residues == [1, 3, 5, 7]


def test_flanking_residue_that_needs_a_rebuild_becomes_a_target():
    units = _units("KKKKSRKKKK")
    specs = _windows(units, 1)
    assert [_res(s) for s in specs] == [[3, 4, 5, 6]]
    assert specs[0].target_residues == [4, 5]


def test_circular_window_wraps_and_merges_across_the_end():
    units = _units("RKKKKKKKKK")
    specs = _windows(units, 1, circular={0})
    assert [_res(s) for s in specs] == [[9, 0, 1]]
    units = _units("RKKKKKKKKR")
    specs = _windows(units, 1, circular={0})
    assert [_res(s) for s in specs] == [[8, 9, 0, 1]]


def test_small_ring_becomes_one_fragment_without_cuts():
    units = _units("KKRKKK")
    specs = _windows(units, 3, circular={0})
    assert sorted(_res(specs[0])) == list(range(6))
    assert not assign_boundaries(specs[0], units, circular_chains={0})
    assert specs[0].n_boundary == [] and specs[0].c_boundary == [] and specs[0].synthetic_caps == []


def test_boundary_atoms_n_side_c_o_ca_and_c_side_n_ca():
    units = _units("KKKKRKKKK")
    spec = _windows(units, 1)[0]
    assign_boundaries(spec, units)
    assert spec.n_boundary == [22, 23, 21]           # C, O, CA of residue 2
    assert spec.c_boundary == [60, 61]               # N, CA of residue 6


@pytest.mark.parametrize("extra, name", [({"pro": (6,)}, 65), ({"nme": (6,)}, 66)])
def test_c_side_boundary_keeps_pro_cd_or_n_methyl_carbon(extra, name):
    units = _units("KKKKRKKKK", **extra)
    spec = _windows(units, 1)[0]
    assign_boundaries(spec, units)
    assert spec.c_boundary == [60, 61, name]


def test_window_at_terminus_keeps_the_real_end_group():
    units = _units("RKKKK")
    spec = _windows(units, 1)[0]
    assign_boundaries(spec, units)
    assert spec.n_boundary == [] and spec.c_boundary == [20, 21] and not spec.synthetic_caps


def test_boundary_on_template_break_extends_the_window():
    units = _units("KKKKKRKKKK", breaks=(5,))
    spec = _windows(units, 0)[0]
    assert assign_boundaries(spec, units)
    assert _res(spec) == [4, 5] and spec.target_residues == [5]
    assert spec.n_boundary == [32, 33, 31] and not spec.synthetic_caps


def test_cap_fallback_after_two_extensions():
    units = _units("KKKKKRKKKK", breaks=(3, 4, 5))
    spec = _windows(units, 0)[0]
    assign_boundaries(spec, units)
    assert _res(spec) == [3, 4, 5]
    assert spec.n_boundary == []
    assert spec.synthetic_caps == [{"cap": "ACE", "side": "N", "residue": "X4", "reason": "template_break"}]
    assert spec.c_boundary == [60, 61]


def test_c_side_cap_fallback():
    units = _units("KKKRKKKKK", breaks=(4, 5, 6))
    spec = _windows(units, 0)[0]
    assign_boundaries(spec, units)
    assert _res(spec) == [3, 4, 5]
    assert spec.synthetic_caps == [{"cap": "NME", "side": "C", "residue": "X6", "reason": "template_break"}]


def _anchor_spec(units, k=1):
    spec = _windows(units, k)[0]
    assign_boundaries(spec, units)
    return spec


def test_anchors_backbone():
    units = _units("KKKKRKKKK")
    anchors = select_anchors(_anchor_spec(units), units, "backbone")
    expected = {22, 23, 21} | {60, 61} | {30, 31, 32, 33} | {50, 51, 52, 53} | {40, 41, 42, 43}
    assert set(anchors) == expected
    assert anchors[31] == (31.0, 0.0, 0.0)


def test_anchors_backbone_cb_and_flank_heavy():
    units = _units("KKKKRKKKK", pro=(3,))
    spec = _anchor_spec(units)
    cb = set(select_anchors(spec, units, "backbone_cb")) - set(select_anchors(spec, units, "backbone"))
    assert cb == {34, 54}                         # CB of the kept window residues, not of the target
    heavy = set(select_anchors(spec, units, "flank_heavy")) - set(select_anchors(spec, units, "backbone"))
    assert heavy == {34, 35, 54}


def test_target_backbone_is_anchored_only_when_unchanged():
    units = _units("KKKKRKKKK", backbone_changed=(4,))
    anchors = select_anchors(_anchor_spec(units), units, "backbone")
    assert not {40, 41, 42, 43} & set(anchors)
    units = _units("KKKKUKKKK")
    assert not {40, 41, 42, 43} & set(select_anchors(_anchor_spec(units), units, "backbone"))


def test_unknown_anchor_set_is_rejected():
    units = _units("KKRKK")
    with pytest.raises(ValueError):
        select_anchors(_anchor_spec(units), units, "everything")


def test_new_crosslink_between_kept_residues_rebuilds_both_ends():
    units = _units("KKKKKKKK")
    links = [CrosslinkInfo(atoms=(14, 64), residues=(1, 6), status="new"),
             CrosslinkInfo(atoms=(20, 70), residues=(2, 7), status="new")]
    apply_new_crosslinks(units, links)
    assert units[1].action == ResidueAction.REBUILD_SIDECHAIN and units[1].reasons == ["new_crosslink"]
    assert units[6].action == ResidueAction.REBUILD_SIDECHAIN
    assert units[2].action == ResidueAction.REBUILD_FULL and not units[2].backbone_unchanged


# --------------------------------------------------------------------------
# Through the service, with the monomer library
# --------------------------------------------------------------------------

TEMPLATE = "A-K-L-A-E-A-L-K-A-F"


@pytest.fixture(scope="module")
def library():
    try:
        from app.lib.conformer import get_molecule

        get_molecule("A-A")
    except Exception as exc:  # noqa: BLE001
        pytest.skip(f"monomer library unavailable: {exc}")


@lru_cache(maxsize=None)
def _self_template(biln: str, seed: int = 11, backbone_only: bool = False):
    from app.lib.conformer import get_molecule
    from app.services.structures import _chains_from_pdb

    rd_mol, _pp, _seq = get_molecule(biln)
    mol = Chem.AddHs(rd_mol, addResidueInfo=True)
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    pdb = Chem.MolToPDBBlock(Chem.RemoveHs(mol))
    if backbone_only:
        pdb = "\n".join(
            ln for ln in pdb.splitlines()
            if not ln.startswith(("ATOM", "HETATM")) or ln[12:16].strip() in ("N", "CA", "C", "O", "OXT")
        )
    return pdb, _chains_from_pdb(pdb)


def _report(monkeypatch, biln, *, template=TEMPLATE, backbone_only=False, start=1, end=None, offset=0,
            masks=(), unresolved=(), options=None, mappings=None):
    from app.services import pypept_service

    pdb, chains = _self_template(template, backbone_only=backbone_only)
    chains = copy.deepcopy(chains)
    for slot in chains[0]["residues"]:
        if slot["resid"] in unresolved:
            slot["observed"] = False
    monkeypatch.setattr(pypept_service, "get_template_chains", lambda tid: (pdb, chains, {"_id": tid}))
    mappings = mappings or [{"enabled": True, "chain_id": "A", "start": start,
                             "end": end or chains[0]["length"], "offset": offset,
                             "manual_masks": list(masks), "seq_idx": 0}]
    return pypept_service.template_mapping_report(biln, "t", mappings, embedding_options=options,
                                                  include_preflight=False)


def _plan(monkeypatch, biln, **kw):
    report = _report(monkeypatch, biln, **kw)
    assert report.get("rebuild_plan_error") is None
    return report["rebuild_plan"]


def _by_label(plan):
    return {r["label"]: r for r in plan["residues"]}


def test_report_keeps_existing_keys_and_adds_rebuild_plan(library, monkeypatch):
    report = _report(monkeypatch, TEMPLATE)
    assert {"chains", "issues", "warnings", "blocking", "anchors_total", "rebuild_plan"} <= set(report)
    plan = report["rebuild_plan"]
    assert plan["mode"] == "local_rebuild" and plan["route_reasons"] == []
    assert plan["counts"]["keep"] == 10 and plan["fragments"] == [] and not plan["blocking"]


@pytest.mark.parametrize("edit, action, reasons, backbone_unchanged", [
    ("F", "rebuild_full", ["identity_changed"], True),
    ("meA", "rebuild_full", ["n_methylation_change"], False),
    ("dA", "rebuild_full", ["chirality_change"], False),
    ("P", "rebuild_full", ["proline_change"], False),
    ("bAla", "rebuild_full", ["not_amino_acid"], False),
])
def test_classification_of_edited_residue(library, monkeypatch, edit, action, reasons, backbone_unchanged):
    tokens = TEMPLATE.split("-")
    tokens[3] = edit
    plan = _plan(monkeypatch, "-".join(tokens))
    residue = _by_label(plan)[f"{edit}4"]
    assert (residue["action"], residue["reasons"], residue["backbone_unchanged"]) == (action, reasons, backbone_unchanged)
    assert [r["label"] for r in plan["residues"] if r["action"] != "keep"] == [f"{edit}4"]
    fragment, = plan["fragments"]
    assert fragment["residues"] == ["K2", "L3", f"{edit}4", "E5", "A6"]
    assert fragment["n_boundary"] == ["A1:C", "A1:O", "A1:CA"] and fragment["c_boundary"] == ["L7:N", "L7:CA"]
    assert (f"{edit}4:CA" in fragment["anchors"]) is backbone_unchanged


def test_pro_boundary_includes_cd(library, monkeypatch):
    tokens = "A-K-L-A-E-A-P-K-A-F".split("-")
    tokens[3] = "F"
    plan = _plan(monkeypatch, "-".join(tokens), template="A-K-L-A-E-A-P-K-A-F")
    assert plan["fragments"][0]["c_boundary"] == ["P7:N", "P7:CA", "P7:CD"]


def test_masked_and_unresolved_slots_are_rebuilt(library, monkeypatch):
    plan = _plan(monkeypatch, TEMPLATE, masks=[4], unresolved=[7])
    by = _by_label(plan)
    assert (by["E5"]["action"], by["E5"]["reasons"], by["E5"]["backbone_unchanged"]) == ("rebuild_full", ["masked"], False)
    assert (by["L7"]["action"], by["L7"]["reasons"]) == ("rebuild_full", ["unresolved"])
    assert [f["targets"] for f in plan["fragments"]] == [["E5", "L7"]]


def test_backbone_only_template_rebuilds_side_chains(library, monkeypatch):
    plan = _plan(monkeypatch, TEMPLATE, backbone_only=True)
    by = _by_label(plan)
    assert by["A1"]["action"] == "rebuild_sidechain" and by["A1"]["details"]["missing_atoms"] == ["CB"]
    assert by["K2"]["action"] == "rebuild_sidechain" and by["K2"]["backbone_unchanged"]
    assert plan["mode"] == "global_restrained" and plan["route_reasons"] == ["rebuild_fraction_above_max"]


def test_unmapped_tail_gets_a_one_sided_window(library, monkeypatch):
    plan = _plan(monkeypatch, "G-G-" + TEMPLATE, offset=2)
    by = _by_label(plan)
    assert by["G1"]["action"] == "unmapped" and by["G1"]["reasons"] == ["outside_mapping"]
    fragment, = plan["fragments"]
    assert fragment["residues"] == ["G1", "G2", "A3", "K4"] and fragment["targets"] == ["G1", "G2"]
    assert fragment["n_boundary"] == [] and fragment["c_boundary"] == ["L5:N", "L5:CA"]
    assert plan["mode"] == "local_rebuild"


def test_whole_unmapped_chain_routes_to_global_restrained(library, monkeypatch):
    plan = _plan(monkeypatch, TEMPLATE + ".G-G-G")
    assert plan["mode"] == "global_restrained" and "unmapped_chain" in plan["route_reasons"]
    assert {r["label"] for r in plan["residues"] if r["reasons"] == ["no_chain_mapping"]} == {"G1/2", "G2/2", "G3/2"}


def test_rebuild_fraction_above_max_routes_to_global_restrained(library, monkeypatch):
    plan = _plan(monkeypatch, TEMPLATE, masks=[0, 1, 2, 3, 4, 5, 6])
    assert plan["rebuild_fraction"] == 0.7 and plan["mode"] == "global_restrained"
    assert plan["route_reasons"] == ["rebuild_fraction_above_max"]
    plan = _plan(monkeypatch, TEMPLATE, masks=[0, 1, 2, 3, 4, 5, 6],
                 options={"template": {"max_rebuild_fraction": 0.8}})
    assert plan["mode"] == "local_rebuild"


def test_requested_global_mode_is_reported(library, monkeypatch):
    plan = _plan(monkeypatch, TEMPLATE, options={"template": {"template_mode": "global_restrained"}})
    assert plan["mode"] == "global_restrained" and plan["requested_mode"] == "global_restrained"
    assert plan["route_reasons"] == ["requested"]


def test_flank_size_and_anchor_set_options_apply(library, monkeypatch):
    tokens = TEMPLATE.split("-")
    tokens[4] = "F"
    plan = _plan(monkeypatch, "-".join(tokens), options={"template": {"flank_size": 0}})
    assert plan["fragments"][0]["residues"] == ["F5"]
    backbone = _plan(monkeypatch, "-".join(tokens))["fragments"][0]["n_anchors"]
    heavy = _plan(monkeypatch, "-".join(tokens), options={"template": {"anchor_atom_set": "flank_heavy"}})
    assert heavy["anchor_atom_set"] == "flank_heavy" and heavy["fragments"][0]["n_anchors"] > backbone


DISULFIDE = "A-C(1,3)-L-A-E-A-C(1,3)-K-A-F"


def test_disulfide_to_kept_residue_is_anchored(library, monkeypatch):
    plan = _plan(monkeypatch, "A-C(1,3)-L-F-E-A-C(1,3)-K-A-F", template=DISULFIDE)
    link, = plan["crosslinks"]
    assert link["status"] == "present" and link["handling"] == "anchored"
    assert link["anchored_atoms"] == ["C7:SG", "C7:CB", "C7:CA"]
    fragment, = plan["fragments"]
    assert fragment["residues"] == ["C2", "L3", "F4", "E5", "A6"]
    assert {"C7:SG", "C7:CB", "C7:CA"} <= set(fragment["anchors"])


def test_crosslink_between_rebuilt_residues_merges_their_windows(library, monkeypatch):
    plan = _plan(monkeypatch, DISULFIDE, template=DISULFIDE, masks=[1, 6], options={"template": {"flank_size": 1}})
    fragment, = plan["fragments"]
    assert fragment["residues"] == ["A1", "C2", "L3", "A6", "C7", "K8"]
    assert fragment["targets"] == ["C2", "C7"]
    assert fragment["n_boundary"] == ["E5:C", "E5:O", "E5:CA"]
    assert fragment["c_boundary"] == ["A4:N", "A4:CA", "A9:N", "A9:CA"]
    assert plan["crosslinks"][0]["handling"] == "merged"


def test_new_crosslink_far_apart_in_template_is_blocking(library, monkeypatch):
    plan = _plan(monkeypatch, "C(1,3)-K-L-A-E-A-L-K-A-C(1,3)")
    link, = plan["crosslinks"]
    assert link["status"] == "incompatible" and link["template_distance"] > link["allowed_distance"]
    assert plan["blocking"] and plan["errors"][0]["code"] == "crosslink_incompatible_with_template"
    assert plan["errors"][0]["residues"] == ["C1", "C10"]
    plan = _plan(monkeypatch, "C(1,3)-K-L-A-E-A-L-K-A-C(1,3)",
                 options={"template": {"template_mode": "global_restrained"}})
    assert plan["errors"] and not plan["blocking"]


CYCLIC = "A(1,1)-K-L-A-E-A-L-K-A-F(1,2)"


def test_head_to_tail_window_wraps(library, monkeypatch):
    plan = _plan(monkeypatch, "F(1,1)-K-L-A-E-A-L-K-A-F(1,2)", template=CYCLIC,
                 options={"template": {"flank_size": 1}})
    assert plan["circular_chains"] == [0] and plan["crosslinks"] == []
    fragment, = plan["fragments"]
    assert fragment["residues"] == ["F10", "F1", "K2"]
    assert fragment["n_boundary"] == ["A9:C", "A9:O", "A9:CA"] and fragment["c_boundary"] == ["L3:N", "L3:CA"]

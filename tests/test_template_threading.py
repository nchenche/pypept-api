"""Template residue-slot model and slot-based threading.

Covers unresolved residues (REMARK 465 and inferred gaps), non-standard polymer
residues, insertion codes, backbone-atom extraction/validation, mapping with
masks, BILN chain pairing (seq_idx) and coordinate-based superposition.
"""
from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from rdkit.Geometry import Point3D

from app.lib.conformer import (
    ScaffoldMapping,
    align_conformers_to_points,
    assign_mapping_chains,
    set_atom_mapping_from_slots,
)
from app.services.structures import (
    _chains_from_pdb,
    _classify_polymer_residues,
    _filter_pdb_backbone_only,
    _parse_missing_residues,
    _template_chain_warnings,
    extract_slot_backbones,
    resolve_slot_slice,
)


# --------------------------------------------------------------------------
# Helpers: realistic backbone geometry from RDKit, then PDB line edits
# --------------------------------------------------------------------------

def _peptide_atom_lines(seq: str = "AAAAAAAA", seed: int = 7) -> list[str]:
    mol = Chem.AddHs(Chem.MolFromSequence(seq))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    mol = Chem.RemoveHs(mol)
    block = Chem.MolToPDBBlock(mol)
    return [ln for ln in block.splitlines() if ln.startswith(("ATOM", "HETATM"))]


def _resseq(line: str) -> int:
    return int(line[22:26])


def _set_residue(lines, resseq, *, resname=None, het=None, new_resseq=None, icode=None):
    out = []
    for ln in lines:
        if _resseq(ln) == resseq:
            if het is not None:
                ln = ("HETATM" if het else "ATOM  ") + ln[6:]
            if resname is not None:
                ln = ln[:17] + f"{resname:>3}" + ln[20:]
            if new_resseq is not None:
                ln = ln[:22] + f"{new_resseq:>4}" + ln[26:]
            if icode is not None:
                ln = ln[:26] + (icode or " ") + ln[27:]
        out.append(ln)
    return out


def _drop_residues(lines, resseqs):
    return [ln for ln in lines if _resseq(ln) not in set(resseqs)]


def _pdb(lines, header=()):
    return "\n".join(list(header) + list(lines)) + "\nEND\n"


def _chain(chains, cid="A"):
    return next(c for c in chains if c["id"] == cid)


# --------------------------------------------------------------------------
# Residue model
# --------------------------------------------------------------------------

def test_remark465_residues_become_unobserved_slots():
    lines = _drop_residues(_peptide_atom_lines(), [4, 5])
    header = [
        "REMARK 465 MISSING RESIDUES",
        "REMARK 465   M RES C SSSEQI",
        "REMARK 465     GLY A     4",
        "REMARK 465     SER A     5",
    ]
    text = _pdb(lines, header)
    assert _parse_missing_residues(text) == {"A": [(4, "", "GLY"), (5, "", "SER")]}

    chain = _chain(_chains_from_pdb(text))
    assert [r["resid"] for r in chain["residues"]] == [1, 2, 3, 4, 5, 6, 7, 8]
    assert [r["observed"] for r in chain["residues"]] == [True] * 3 + [False] * 2 + [True] * 3
    assert chain["sequence"] == "AAA--AAA"
    assert chain["length"] == 8 and chain["observed_length"] == 6
    missing = chain["residues"][3]
    assert missing["resname"] == "GLY" and missing["resn"] == "G"
    assert missing["missing_source"] == "remark465"
    # A gap explained by missing slots is not reported as an extra break.
    assert not any(r["break_before"] for r in chain["residues"])
    assert any("2 unresolved" in w for w in _template_chain_warnings([chain]))


def test_missing_residues_are_read_before_standardization():
    """parse_pdb_file passes raw-text REMARK 465 to the standardized text."""
    lines = _drop_residues(_peptide_atom_lines(), [4])
    raw = _pdb(lines, ["REMARK 465     GLY A     4"])
    standardized_like = _pdb(lines)  # REMARK records dropped
    chain = _chain(_chains_from_pdb(standardized_like, missing_residues=_parse_missing_residues(raw)))
    assert [r["resid"] for r in chain["residues"]] == list(range(1, 9))
    assert chain["residues"][3]["observed"] is False


def test_numbering_jump_with_break_infers_slots_without_remark465():
    lines = _drop_residues(_peptide_atom_lines(), [4, 5])
    chain = _chain(_chains_from_pdb(_pdb(lines)))
    assert [r["resid"] for r in chain["residues"]] == [1, 2, 3, 4, 5, 6, 7, 8]
    inferred = [r for r in chain["residues"] if not r["observed"]]
    assert [r["missing_source"] for r in inferred] == ["inferred", "inferred"]
    assert all(r["resname"] == "UNK" and r["resn"] == "X" for r in inferred)
    assert all(r["is_modified"] is False for r in inferred)


def test_break_without_numbering_jump_is_flagged():
    lines = _drop_residues(_peptide_atom_lines(), [4, 5])
    # Renumber 6..8 -> 4..6: contiguous numbering, but no peptide bond 3->4.
    for old, new in ((6, 4), (7, 5), (8, 6)):
        lines = _set_residue(lines, old, new_resseq=new)
    chain = _chain(_chains_from_pdb(_pdb(lines)))
    assert [r["resid"] for r in chain["residues"]] == [1, 2, 3, 4, 5, 6]
    assert all(r["observed"] for r in chain["residues"])
    assert [r["break_before"] for r in chain["residues"]] == [False, False, False, True, False, False]
    assert any("backbone break" in w for w in _template_chain_warnings([chain]))


def test_nonstandard_hetatm_residue_is_a_slot_and_cap_is_not():
    lines = _peptide_atom_lines()
    lines = _set_residue(lines, 3, resname="AIB", het=True)
    # Turn residue 1 into an ACE-like cap: keep only C/O atoms, rename.
    lines = [
        ln for ln in lines
        if not (_resseq(ln) == 1 and ln[12:16].strip() not in ("C", "O"))
    ]
    lines = _set_residue(lines, 1, resname="ACE", het=True)
    text = _pdb(lines)

    polymer = _classify_polymer_residues(text)
    assert ("A", 3, "") in polymer
    assert ("A", 1, "") in polymer  # covalently chained cap

    chain = _chain(_chains_from_pdb(text))
    names = [r["resname"] for r in chain["residues"]]
    assert "ACE" not in names  # no alpha backbone -> not a threading slot
    aib = next(r for r in chain["residues"] if r["resname"] == "AIB")
    assert aib["is_het"] is True and aib["is_modified"] is True and aib["resn"] == "X"


def test_non_protein_chains_are_not_listed():
    lines = _peptide_atom_lines()
    water = "HETATM 9999  O   HOH B 500      50.000  50.000  50.000  1.00 20.00           O"
    chains = _chains_from_pdb(_pdb(lines + [water]))
    assert [c["id"] for c in chains] == ["A"]


def test_insertion_codes_are_kept_and_ordered():
    lines = _peptide_atom_lines()
    lines = _set_residue(lines, 4, new_resseq=3, icode="A")
    chain = _chain(_chains_from_pdb(_pdb(lines)))
    keys = [(r["resid"], r["icode"]) for r in chain["residues"]]
    assert keys == [(1, ""), (2, ""), (3, ""), (3, "A"), (5, ""), (6, ""), (7, ""), (8, "")]
    # end=3 must include 3A (last slot carrying that number)
    sliced = resolve_slot_slice(chain["residues"], 2, 3)
    assert [(r["resid"], r["icode"]) for r in sliced] == [(2, ""), (3, ""), (3, "A")]
    # Explicit boundary insertion codes select exact slots.
    sliced = resolve_slot_slice(chain["residues"], 3, 5, start_icode="A")
    assert [(r["resid"], r["icode"]) for r in sliced] == [(3, "A"), (5, "")]
    sliced = resolve_slot_slice(chain["residues"], 2, 3, end_icode="")
    assert [(r["resid"], r["icode"]) for r in sliced] == [(2, ""), (3, "")]


def test_resolve_slot_slice_matches_frontend_semantics():
    residues = [{"resid": n} for n in (5, 6, 7, 10, 11)]
    ids = lambda rs: [r["resid"] for r in rs]
    assert ids(resolve_slot_slice(residues, 6, 10)) == [6, 7, 10]
    assert ids(resolve_slot_slice(residues, 1, 6)) == [5, 6]          # start clamped
    assert ids(resolve_slot_slice(residues, 8, 11)) == [7, 10, 11]    # closest lower start
    assert ids(resolve_slot_slice(residues, 6, 99)) == [6, 7, 10, 11] # end clamped
    assert ids(resolve_slot_slice(residues, 10, 6)) == [10]           # end < start
    assert resolve_slot_slice([], 1, 2) == []


def test_backbone_only_filter_keeps_polymer_hetatm_backbone():
    lines = _set_residue(_peptide_atom_lines(), 3, resname="AIB", het=True)
    lines.append("HETATM 9998 ZN    ZN A 900      40.000  40.000  40.000  1.00 20.00          ZN")
    text = _pdb(lines)
    filtered, _w = _filter_pdb_backbone_only(text, _classify_polymer_residues(text))
    aib = [ln for ln in filtered.splitlines() if ln.startswith("HETATM") and ln[17:20] == "AIB"]
    assert sorted(ln[12:16].strip() for ln in aib) == ["C", "CA", "N", "O"]
    assert " ZN " not in filtered


# --------------------------------------------------------------------------
# Backbone extraction
# --------------------------------------------------------------------------

def test_extract_slot_backbones_reads_atoms_by_name():
    lines = _set_residue(_drop_residues(_peptide_atom_lines(), [5]), 3, resname="AIB", het=True)
    text = _pdb(lines, ["REMARK 465     ALA A     5"])
    chain = _chain(_chains_from_pdb(text))
    slots = resolve_slot_slice(chain["residues"], 2, 6)
    backbones, warnings = extract_slot_backbones(text, "A", slots)

    assert [b["resid"] for b in backbones] == [2, 3, 4, 5, 6]
    assert backbones[1]["resname"] == "AIB"
    assert set(backbones[1]["atoms"]) == {"N", "CA", "C", "O"}
    assert backbones[3]["observed"] is False and backbones[3]["atoms"] == {}
    assert warnings == []


def test_extract_slot_backbones_rejects_bad_geometry_and_wrong_element():
    lines = _peptide_atom_lines()
    out = []
    for ln in lines:
        name = ln[12:16].strip()
        if _resseq(ln) == 2 and name == "N":
            x = float(ln[30:38]) + 3.0  # break N-CA bond length
            ln = ln[:30] + f"{x:8.3f}" + ln[38:]
        if _resseq(ln) == 3 and name == "O":
            ln = ln[:12] + " OT1" + ln[16:]  # terminal alias accepted
        if _resseq(ln) == 4 and name == "CA":
            ln = ln[:76] + "CA" + ln[78:]  # calcium named CA: not an alpha carbon
        out.append(ln)
    text = _pdb(out)
    chain = _chain(_chains_from_pdb(text, polymer_keys={("A", n, "") for n in range(1, 9)}))
    slots = [r for r in chain["residues"] if r["resid"] in (2, 3, 4)]
    backbones, warnings = extract_slot_backbones(text, "A", slots)

    assert "N" not in backbones[0]["atoms"] and "CA" in backbones[0]["atoms"]
    assert "O" in backbones[1]["atoms"]
    assert backbones[2]["atoms"] == {}
    assert any("N-CA distance" in w for w in warnings)
    assert any("no alpha carbon" in w for w in warnings)


# --------------------------------------------------------------------------
# Mapping, chain pairing and superposition
# --------------------------------------------------------------------------

def _slot_bb(resid, atoms=True, break_before=False):
    xyz = {"N": (0.0, 0.0, float(resid)), "CA": (1.0, 0.0, float(resid)),
           "C": (2.0, 0.0, float(resid)), "O": (2.0, 1.0, float(resid))}
    return {"resid": resid, "icode": "", "resname": "ALA", "observed": atoms,
            "break_before": break_before, "atoms": xyz if atoms else {}}


def _design_bb(j):
    base = 10 * j
    return {"N": base, "CA": base + 1, "C": base + 2, "O": base + 3}


def test_mapping_skips_masks_unresolved_slots_and_non_aa_monomers():
    backbone_chain = [_design_bb(0), {}, _design_bb(2), _design_bb(3), _design_bb(4)]
    slots = [_slot_bb(1), _slot_bb(2), _slot_bb(3, atoms=False), _slot_bb(4), _slot_bb(5)]
    mapping, warnings = set_atom_mapping_from_slots(backbone_chain, slots, manual_masks=[4])

    assert set(mapping.position_map) == {0, 1, 2, 3, 30, 31, 32, 33}
    p = mapping.position_map[30]
    assert (p.x, p.y, p.z) == (0.0, 0.0, 4.0)
    assert len(mapping.ref_points) == 8
    assert warnings == []


def test_mapping_warns_on_break_between_bonded_designed_residues():
    backbone_chain = [_design_bb(0), _design_bb(1)]
    slots = [_slot_bb(1), _slot_bb(9, break_before=True)]
    _mapping, warnings = set_atom_mapping_from_slots(backbone_chain, slots, manual_masks=[])
    assert len(warnings) == 1 and "break" in warnings[0]
    _mapping, warnings = set_atom_mapping_from_slots(backbone_chain, slots, manual_masks=[1])
    assert warnings == []


def _sm(seq_idx=None):
    return ScaffoldMapping(enabled=True, chain_id="A", start=1, end=5, offset=0,
                           manual_masks=[], seq_idx=seq_idx)


def test_assign_mapping_chains_uses_seq_idx_with_legacy_fallback():
    assert assign_mapping_chains([_sm(1)], n_chains=2) == [1]
    assert assign_mapping_chains([_sm(), _sm()], n_chains=2) == [0, 1]
    assert assign_mapping_chains([_sm(1), _sm()], n_chains=2) == [0, 1]
    with pytest.raises(ValueError):
        assign_mapping_chains([_sm(0), _sm(0)], n_chains=2)
    with pytest.raises(ValueError):
        assign_mapping_chains([_sm(2)], n_chains=2)


def test_align_conformers_to_points_recovers_rigid_motion():
    mol = Chem.AddHs(Chem.MolFromSequence("AAAA"))
    assert AllChem.EmbedMolecule(mol, randomSeed=11) == 0
    conf = mol.GetConformer()
    idxs = list(range(0, mol.GetNumAtoms(), 3))
    ref = [(i, Point3D(*conf.GetAtomPosition(i))) for i in idxs]

    theta = np.deg2rad(40.0)
    T = np.eye(4)
    T[:3, :3] = [[np.cos(theta), -np.sin(theta), 0], [np.sin(theta), np.cos(theta), 0], [0, 0, 1]]
    T[:3, 3] = [5.0, -3.0, 2.0]
    rdMolTransforms.TransformConformer(conf, T)

    rmsds = align_conformers_to_points(mol, ref)
    assert len(rmsds) == 1 and rmsds[0] < 1e-3
    assert align_conformers_to_points(mol, ref[:2]) == []

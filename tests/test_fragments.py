"""Fragment extraction, placement, scoring and grafting (plan §4.4, §4.6, §12 "Fragments", PR 8).

Peptides are built with ``Chem.MolFromSequence`` (PDB residue info included); no Mongo needed.
"""

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

from app.lib.embedding.fragments import extract_fragment, residue_atoms_from_pdb_info
from app.lib.embedding.graft import (
    ANCHOR_RMSD_FLAG,
    ContextEnergy,
    GraftContext,
    graft,
    graft_atoms_for,
    kabsch_transform,
    place_candidates,
    score_in_context,
)
from app.lib.embedding.rebuild_plan import CrosslinkInfo, FragmentSpec
from app.lib.embedding.validate import graph_stereo

SEQ = "AKDFAEPGA"   # residues 0..8; P at 6


def _peptide(seq: str = SEQ, *, charged: bool = True) -> Chem.Mol:
    mol = Chem.RWMol(Chem.MolFromSequence(seq))
    if charged:   # zwitterion-like protonation states, as after protonate_romol_for_ph
        for atom in mol.GetAtoms():
            name = atom.GetPDBResidueInfo().GetName().strip()
            res = atom.GetPDBResidueInfo().GetResidueName()
            if (res, name) in (("LYS", "NZ"),):
                atom.SetFormalCharge(1)
            if (res, name) in (("ASP", "OD2"), ("GLU", "OE2")):
                atom.SetFormalCharge(-1)
        Chem.SanitizeMol(mol)
    return mol.GetMol()


def _embedded(seq: str = SEQ, seed: int = 7) -> Chem.Mol:
    """Heavy-atom peptide with one 3D conformer (the 'template')."""
    mol = Chem.AddHs(_peptide(seq), addResidueInfo=True)
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    return Chem.RemoveHs(mol)


def _res(mol):
    return residue_atoms_from_pdb_info(mol, range(len(SEQ)))


def _atom(mol, g, name):
    return next(a for a in _res(mol)[g] if mol.GetAtomWithIdx(a).GetPDBResidueInfo().GetName().strip() == name)


def _xyz(mol, idx):
    p = mol.GetConformer().GetAtomPosition(idx)
    return (p.x, p.y, p.z)


def _spec(mol, *, window=(2, 3, 4), targets=(3,), anchor_names=("N", "CA", "C", "O"), caps=(), with_coords=True,
          crosslinks=()):
    """Window of residues 2..4 around target 3, with real boundaries on residues 1 and 5."""
    lo, hi = window[0], window[-1]
    n_boundary = [_atom(mol, lo - 1, n) for n in ("C", "O", "CA")] if lo - 1 >= 0 else []
    c_side = ("N", "CA", "CD") if SEQ[hi + 1] == "P" else ("N", "CA")
    c_boundary = [_atom(mol, hi + 1, n) for n in c_side] if hi + 1 < len(SEQ) else []
    anchor_atoms = n_boundary + c_boundary + [
        _atom(mol, g, n) for g in window if g not in targets for n in anchor_names
    ]
    anchors = {a: _xyz(mol, a) for a in anchor_atoms} if with_coords else {}
    return FragmentSpec("F1", [0], list(window), list(targets), n_boundary=n_boundary, c_boundary=c_boundary,
                        synthetic_caps=list(caps), anchors=anchors, crosslinks=list(crosslinks))


# --------------------------------------------------------------------------
# Extraction (§4.4)
# --------------------------------------------------------------------------

def test_fragment_sanitises_with_right_hydrogens_and_charges():
    full = _peptide()
    spec = _spec(full, with_coords=False)
    frag = extract_fragment(full, spec)
    heavy = Chem.RemoveHs(frag.mol)
    Chem.SanitizeMol(heavy)
    cut = set(frag.cut_atoms)
    for f, a in frag.frag_to_full.items():
        fa, aa = frag.mol.GetAtomWithIdx(f), full.GetAtomWithIdx(a)
        assert fa.GetSymbol() == aa.GetSymbol()
        assert fa.GetFormalCharge() == aa.GetFormalCharge()
        if a not in cut:
            assert fa.GetTotalNumHs(includeNeighbors=True) == aa.GetTotalNumHs()
    assert sum(a.GetFormalCharge() for a in heavy.GetAtoms()) == -1     # D3 carboxylate; K2 not in window
    # Boundary CAs become methyls: the fragment ends are acetyl and N-methyl amide caps.
    assert cut == {_atom(full, 1, "CA"), _atom(full, 5, "CA")}
    for a in cut:
        assert frag.mol.GetAtomWithIdx(frag.full_to_frag[a]).GetTotalNumHs(includeNeighbors=True) == 3
    assert not any(atom.GetNumRadicalElectrons() for atom in frag.mol.GetAtoms())


def test_frag_to_full_round_trip():
    full = _peptide()
    frag = extract_fragment(full, _spec(full, with_coords=False))
    assert {v: k for k, v in frag.frag_to_full.items()} == frag.full_to_frag
    assert frag.n_heavy == sum(1 for a in frag.mol.GetAtoms() if a.GetAtomicNum() > 1)
    assert all(frag.mol.GetAtomWithIdx(i).GetAtomicNum() > 1 for i in frag.frag_to_full)   # Hs come last
    for f, a in frag.frag_to_full.items():
        assert (frag.mol.GetAtomWithIdx(f).GetPDBResidueInfo().GetName()
                == full.GetAtomWithIdx(a).GetPDBResidueInfo().GetName())


def test_pro_c_side_cut_keeps_the_tertiary_amide():
    full = _peptide()
    spec = _spec(full, window=(4, 5), targets=(5,), with_coords=False)
    frag = extract_fragment(full, spec)
    cd = frag.mol.GetAtomWithIdx(frag.full_to_frag[_atom(full, 6, "CD")])
    n = frag.mol.GetAtomWithIdx(frag.full_to_frag[_atom(full, 6, "N")])
    assert n.GetTotalNumHs(includeNeighbors=True) == 0 and cd.GetTotalNumHs(includeNeighbors=True) == 3
    assert {nb.GetIdx() for nb in n.GetNeighbors()} >= {cd.GetIdx(), frag.full_to_frag[_atom(full, 6, "CA")]}


def test_window_at_the_terminus_keeps_the_real_end_group():
    full = _peptide()
    spec = _spec(full, window=(0, 1), targets=(0,), with_coords=False)
    frag = extract_fragment(full, spec)
    n_term = frag.mol.GetAtomWithIdx(frag.full_to_frag[_atom(full, 0, "N")])
    assert n_term.GetTotalNumHs(includeNeighbors=True) == 2 and _atom(full, 0, "N") not in frag.cut_atoms


def test_synthetic_cap_uses_the_neighbour_link_atoms_without_anchors():
    full = _embedded()
    cap_atoms = [_atom(full, 1, n) for n in ("C", "O", "CA")]
    spec = _spec(full, caps=[{"cap": "ACE", "side": "N", "residue": "D3", "reason": "template_break",
                              "atoms": cap_atoms}])
    spec.n_boundary = []
    spec.anchors = {a: xyz for a, xyz in spec.anchors.items() if a not in cap_atoms}
    frag = extract_fragment(full, spec)
    assert frag.cap_atoms == set(cap_atoms) and frag.caps[0]["cap"] == "ACE"
    assert not set(frag.full_to_frag[a] for a in cap_atoms) & set(frag.coord_map)
    ca = frag.mol.GetAtomWithIdx(frag.full_to_frag[cap_atoms[2]])
    c = frag.mol.GetAtomWithIdx(frag.full_to_frag[cap_atoms[0]])
    assert ca.GetTotalNumHs(includeNeighbors=True) == 3                       # acetyl methyl
    assert frag.mol.GetBondBetweenAtoms(c.GetIdx(), frag.full_to_frag[_atom(full, 2, "N")]) is not None


def test_coord_map_is_centred_on_the_anchors():
    full = _embedded()
    spec = _spec(full)
    frag = extract_fragment(full, spec)
    assert set(frag.coord_map) == {frag.full_to_frag[a] for a in spec.anchors}
    centre = np.array([[p.x, p.y, p.z] for p in frag.coord_map.values()]).mean(axis=0)
    assert np.allclose(centre, 0.0, atol=1e-9)
    for a, xyz in spec.anchors.items():
        p = frag.anchor_points[frag.full_to_frag[a]]
        assert np.allclose([p.x, p.y, p.z], xyz)


def test_cut_through_an_aromatic_ring_sanitises():
    full = _peptide()
    # A crosslink anchor path ending inside the F4 ring: CG and CD1 are kept, the rest of the ring is not.
    link = CrosslinkInfo(atoms=(0, 0), residues=(1, 3), status="present", handling="anchored",
                         anchored_atoms=[_atom(full, 3, "CB"), _atom(full, 3, "CG"), _atom(full, 3, "CD1")])
    spec = _spec(full, window=(1,), targets=(1,), with_coords=False, crosslinks=[link])
    frag = extract_fragment(full, spec)
    cg = frag.mol.GetAtomWithIdx(frag.full_to_frag[_atom(full, 3, "CG")])
    assert not cg.GetIsAromatic() and _atom(full, 3, "CG") in frag.cut_atoms


def test_window_stereocentres_keep_their_handedness():
    full = _embedded()
    spec = _spec(full)
    frag = extract_fragment(full, spec)
    assert AllChem.EmbedMolecule(frag.mol, randomSeed=3) == 0

    def volume(mol, idx, conf):
        ca = idx["CA"]
        p = conf.GetPositions()
        return np.dot(np.cross(p[idx["N"]] - p[ca], p[idx["C"]] - p[ca]), p[idx["CB"]] - p[ca])

    for g in (2, 3, 4):
        full_idx = {n: _atom(full, g, n) for n in ("N", "CA", "C", "CB")}
        frag_idx = {n: frag.full_to_frag[a] for n, a in full_idx.items()}
        assert np.sign(volume(full, full_idx, full.GetConformer())) == np.sign(
            volume(frag.mol, frag_idx, frag.mol.GetConformer()))


def test_extract_rejects_hydrogens_and_anchors_outside_the_fragment():
    with pytest.raises(ValueError):
        extract_fragment(Chem.AddHs(_peptide()), _spec(_peptide(), with_coords=False))
    full = _embedded()
    spec = _spec(full)
    spec.anchors[_atom(full, 8, "CA")] = (0.0, 0.0, 0.0)
    with pytest.raises(ValueError):
        extract_fragment(full, spec)


# --------------------------------------------------------------------------
# Placement, scoring and grafting (§4.6)
# --------------------------------------------------------------------------

def _source_conformer(frag, full, *, transform=None) -> int:
    """Fragment conformer holding the template coordinates (Hs at the parent's position),
    optionally moved rigidly."""
    conf = Chem.Conformer(frag.mol.GetNumAtoms())
    for f in range(frag.mol.GetNumAtoms()):
        a = frag.frag_to_full.get(f)
        if a is None:
            a = frag.frag_to_full[frag.mol.GetAtomWithIdx(f).GetNeighbors()[0].GetIdx()]
        xyz = np.array(_xyz(full, a))
        if transform is not None:
            xyz = transform[:3, :3] @ xyz + transform[:3, 3]
        conf.SetAtomPosition(f, Point3D(*xyz))
    return frag.mol.AddConformer(conf, assignId=True)


def _random_transform(seed=0):
    rng = np.random.default_rng(seed)
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1
    t = np.eye(4)
    t[:3, :3], t[:3, 3] = q, rng.normal(scale=20.0, size=3)
    return t


def _context(full, spec, graft_set):
    """Full molecule with every atom outside the graft set at its template position."""
    heavy = Chem.Mol(full)
    heavy.RemoveAllConformers()
    ctx = GraftContext(heavy, stereo_reference=graph_stereo(heavy))
    for a in range(full.GetNumAtoms()):
        if a not in graft_set:
            ctx.set_position(a, _xyz(full, a))
    return ctx


def test_kabsch_recovers_a_rigid_move():
    pts = np.random.default_rng(1).normal(size=(6, 3))
    t = _random_transform(2)
    moved = pts @ t[:3, :3].T + t[:3, 3]
    back = kabsch_transform(moved, pts)
    assert np.allclose(moved @ back[:3, :3].T + back[:3, 3], pts, atol=1e-9)


def test_graft_after_rigid_move_reproduces_the_source_coordinates():
    full = _embedded()
    spec = _spec(full)
    frag = extract_fragment(full, spec)
    cid = _source_conformer(frag, full, transform=_random_transform(5))
    cand, = place_candidates(frag, [cid])
    assert cand.anchor_rmsd < 1e-6 and not cand.flags
    graft_set = graft_atoms_for(frag, _res(full), "targets")
    ctx = _context(full, spec, graft_set)
    graft(ctx, frag, cid, graft_set)
    pos = ctx.positions()
    for a in graft_set:
        assert np.linalg.norm(pos[a] - np.array(_xyz(full, a))) < 1e-6
    assert ctx.placed == set(range(full.GetNumAtoms()))


def test_embedded_fragment_anchor_rmsd_below_threshold():
    """With the mode A parameters (random starting coordinates), RDKit keeps the coordMap atoms
    where asked; an eigenvector start would leave ~1 Å anchor RMSD on some conformers."""
    from app.lib.embedding.options import resolve_options
    from app.lib.embedding.params import build_embed_params

    full = _embedded()
    spec = _spec(full)
    frag = extract_fragment(full, spec)
    from app.lib.embedding.options import effective_timeout_s

    emb = resolve_options(None, mode="local_rebuild").options.embedding
    params = build_embed_params(emb, seed=11, coord_map=frag.coord_map, force_trans_amides=True,
                                timeout_s=effective_timeout_s(emb, frag.mol.GetNumAtoms()))
    ids = list(AllChem.EmbedMultipleConfs(frag.mol, numConfs=3, params=params))
    assert ids
    cands = place_candidates(frag, ids)
    assert all(c.anchor_rmsd < ANCHOR_RMSD_FLAG for c in cands)


def test_score_prefers_the_clash_free_candidate():
    full = _embedded()
    spec = _spec(full)
    frag = extract_fragment(full, spec)
    good = _source_conformer(frag, full)
    bad = _source_conformer(frag, full)
    graft_set = graft_atoms_for(frag, _res(full), "targets")
    ctx = _context(full, spec, graft_set)
    # Inject a clash: move the target's ring CZ onto a kept atom far away in the graph.
    cz, victim = _atom(full, 3, "CZ"), _atom(full, 7, "CA")
    frag.mol.GetConformer(bad).SetAtomPosition(frag.full_to_frag[cz], Point3D(*_xyz(full, victim)))
    cands = [score_in_context(ctx, frag, c, graft_set, clash_factor=0.7) for c in place_candidates(frag, [good, bad])]
    by_id = {c.conf_id: c for c in cands}
    assert by_id[good].clash_score < by_id[bad].clash_score
    assert by_id[good].score < by_id[bad].score
    assert "clash" in by_id[bad].flags and by_id[bad].worst_clashes
    assert min(cands, key=lambda c: c.score).conf_id == good


def _clashing_candidates(full):
    spec = _spec(full)
    frag = extract_fragment(full, spec)
    good, bad = _source_conformer(frag, full), _source_conformer(frag, full)
    graft_set = graft_atoms_for(frag, _res(full), "targets")
    ctx = _context(full, spec, graft_set)
    cz, victim = _atom(full, 3, "CZ"), _atom(full, 7, "CA")
    p = np.array(_xyz(full, victim)) + 0.6
    frag.mol.GetConformer(bad).SetAtomPosition(frag.full_to_frag[cz], Point3D(*p))
    return frag, ctx, graft_set, good, bad, cz


def test_context_energy_scores_and_relaxes_the_candidates():
    full = _embedded()
    frag, ctx, graft_set, good, bad, cz = _clashing_candidates(full)
    cands = place_candidates(frag, [good, bad])
    before = {c.conf_id: np.array(frag.mol.GetConformer(c.conf_id).GetAtomPosition(frag.full_to_frag[cz]))
              for c in cands}
    energy = ContextEnergy(ctx, frag, graft_set, [c.conf_id for c in cands], force_field="MMFF94", steps=200)
    assert set(graft_set) <= set(energy.atoms)
    scored = {c.conf_id: score_in_context(ctx, frag, c, graft_set, clash_factor=0.7, energy=energy)
              for c in cands}
    assert energy.used_force_field == "MMFF94"
    assert all(c.energy is not None and "energy_unavailable" not in c.flags for c in scored.values())
    assert scored[good].energy < scored[bad].energy and scored[good].score < scored[bad].score
    # The minimised coordinates are kept in the fragment conformer (and would be grafted).
    after = np.array(frag.mol.GetConformer(bad).GetAtomPosition(frag.full_to_frag[cz]))
    assert np.linalg.norm(after - before[bad]) > 0.1
    anchors = sorted(frag.anchor_points)
    for i in anchors:   # anchors are never moved by the context minimisation
        p = frag.mol.GetConformer(bad).GetAtomPosition(i)
        assert (p - frag.anchor_points[i]).Length() < 1e-3


def test_context_energy_zero_steps_is_a_single_point():
    full = _embedded()
    frag, ctx, graft_set, good, _bad, cz = _clashing_candidates(full)
    cand, = place_candidates(frag, [good])
    p0 = np.array(frag.mol.GetConformer(good).GetAtomPosition(frag.full_to_frag[cz]))
    energy = ContextEnergy(ctx, frag, graft_set, [good], steps=0)
    score_in_context(ctx, frag, cand, graft_set, clash_factor=0.7, energy=energy)
    assert cand.energy is not None
    assert np.allclose(frag.mol.GetConformer(good).GetAtomPosition(frag.full_to_frag[cz]), p0, atol=1e-6)


def test_inverted_centre_is_flagged_and_never_preferred():
    full = _embedded()
    spec = _spec(full)
    frag = extract_fragment(full, spec)
    good, bad = _source_conformer(frag, full), _source_conformer(frag, full)
    # Mirror the target side chain through the anchored N-CA-C plane: CA (an anchor) is inverted.
    n, ca, c = (np.array(_xyz(full, _atom(full, 3, x))) for x in ("N", "CA", "C"))
    normal = np.cross(n - ca, c - ca)
    normal /= np.linalg.norm(normal)
    conf = frag.mol.GetConformer(bad)
    for a in _res(full)[3]:
        if a in (_atom(full, 3, x) for x in ("N", "CA", "C", "O")):
            continue
        p = np.array(_xyz(full, a))
        conf.SetAtomPosition(frag.full_to_frag[a], Point3D(*(p - 2 * np.dot(p - ca, normal) * normal)))
    graft_set = graft_atoms_for(frag, _res(full), "targets")
    ctx = _context(full, spec, graft_set)
    cands = {c.conf_id: score_in_context(ctx, frag, c, graft_set, clash_factor=0.7)
             for c in place_candidates(frag, [good, bad])}
    assert cands[good].acceptable and not cands[bad].acceptable
    assert "stereo_mismatch" in cands[bad].flags
    assert cands[bad].stereo_mismatches[0]["atom"] == _atom(full, 3, "CA")
    assert cands[good].score < cands[bad].score


def test_graft_scope_targets_or_window_never_moves_anchors_or_caps():
    full = _embedded()
    spec = _spec(full)
    frag = extract_fragment(full, spec)
    targets = graft_atoms_for(frag, _res(full), "targets")
    window = graft_atoms_for(frag, _res(full), "window")
    assert targets == set(_res(full)[3]) - set(spec.anchors)
    assert targets < window
    assert _atom(full, 2, "CB") in window and _atom(full, 2, "CB") not in targets   # flank side chain
    assert not window & set(spec.anchors)
    with pytest.raises(ValueError):
        graft_atoms_for(frag, _res(full), "everything")


# --------------------------------------------------------------------------
# Anchor planarisation (PR 13): template noise leaves anchored sp2 centres slightly pyramidal,
# which ETKDG's planarity check after the ETK stage rejects on every attempt.
# --------------------------------------------------------------------------

def _pyramidal_amide():
    """N-methylacetamide with its carbonyl carbon lifted 0.06 Å out of the O/CA/N plane."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CC(=O)NC"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    pos = mol.GetConformer().GetPositions()
    c, o, ca, n = 1, 2, 0, 3
    normal = np.cross(pos[ca] - pos[o], pos[n] - pos[o])
    normal /= np.linalg.norm(normal)
    plane_c = pos[c] - np.dot(pos[c] - pos[o], normal) * normal
    points = {i: Point3D(*pos[i]) for i in (0, 2, 3, 4)}
    points[c] = Point3D(*(plane_c + 0.06 * normal))
    return mol, points, normal


def test_planarize_trigonal_anchors_moves_only_fully_anchored_sp2_centres():
    from app.lib.embedding.fragments import planarize_trigonal_anchors

    mol, points, _normal = _pyramidal_amide()
    flat, shifts = planarize_trigonal_anchors(mol, points)
    assert list(shifts) == [1] and abs(shifts[1] - 0.06) < 1e-6
    p = {i: np.array([v.x, v.y, v.z]) for i, v in flat.items()}
    normal = np.cross(p[0] - p[2], p[3] - p[2])
    assert abs(np.dot(p[1] - p[2], normal / np.linalg.norm(normal))) < 1e-9
    assert all(flat[i] is points[i] for i in (0, 2, 3, 4))       # other anchors untouched
    assert points[1] is not flat[1]                                 # the input is not modified

    del points[3]                                                   # N not anchored: C can move freely
    assert planarize_trigonal_anchors(mol, points)[1] == {}

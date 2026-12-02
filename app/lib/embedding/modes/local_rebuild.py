"""Local rebuild (mode A, plan §4.1): keep the template coordinates of unchanged residues and
rebuild only the edited ones, fragment by fragment.

Steps: heavy-atom frame (0), template coordinates of every fixed atom (2), for each fragment of
the rebuild plan: extraction, embedding with the anchors as coordMap, placement on the template,
scoring in context (clash + context energy) and grafting (4), hydrogens with ``addCoords=True``
(5), minimisation with position restraints on every template atom (6) and validation (7). On a
validation error, each fragment involved is grafted once more with its next-best candidate,
then ``template.on_fragment_failure`` decides (§4.8). The result is already in the template
frame, so the final alignment of step 8 is not needed.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

from rdkit import Chem
from rdkit.Chem import rdDistGeom

from app.lib.embedding.bounds import bounds_digest, template_bounds
from app.lib.embedding.failures import EmbedLog
from app.lib.embedding.fragments import Fragment, extract_fragment, planarize_trigonal_anchors
from app.lib.embedding.graft import (
    Candidate,
    ContextEnergy,
    GraftContext,
    graft,
    graft_atoms_for,
    place_candidates,
    score_in_context,
)
from app.lib.embedding.minimize import minimize_with_position_restraints
from app.lib.embedding.options import ResolvedOptions, effective_timeout_s
from app.lib.embedding.params import build_embed_params
from app.lib.embedding.rebuild_plan import FragmentSpec, RebuildPlan, ResidueUnit
from app.lib.embedding.runner import EmbedCallContext, run_embed_call
from app.lib.embedding.schedule import fixed_seeds, legacy_seed
from app.lib.embedding.validate import (
    CheckResult,
    check_clashes,
    check_omegas,
    check_stereo,
    check_template_rmsd,
    dihedral_deg,
    graph_stereo,
)

MODE = "local_rebuild"
ProgressCallback = Callable[[Dict[str, Any]], None]


class LocalRebuildError(RuntimeError):
    """Mode A cannot produce a structure; ``reason`` is a stable code."""

    def __init__(self, message: str, *, reason: str, fragment_id: Optional[str] = None,
                 details: Optional[Dict[str, Any]] = None):
        super().__init__(message)
        self.reason = reason
        self.fragment_id = fragment_id
        self.details = details or {}


class RebuildPlanError(LocalRebuildError):
    """The rebuild plan is blocking (decision Q7: new crosslink absent from the template)."""


class FragmentRebuildError(LocalRebuildError):
    """A fragment could not be rebuilt (decision Q6: ``template.on_fragment_failure``)."""


@dataclass
class LocalRebuildResult:
    mol: Chem.Mol                                   # atom order of the input molecule, with Hs and one conformer
    fragments: List[Dict[str, Any]] = field(default_factory=list)
    fixed_atoms: int = 0
    grafted_atoms: int = 0
    elapsed_s: float = 0.0
    validation: Optional[Dict[str, Any]] = None     # {"passed", "round", "checks": [CheckResult.to_dict()]}
    minimization: Optional[Dict[str, Any]] = None   # MinimizationResult.to_dict() of the returned structure
    warnings: List[Dict[str, Any]] = field(default_factory=list)
    retries: List[str] = field(default_factory=list)   # fragments grafted again with their next-best candidate

    def summary(self) -> Dict[str, Any]:
        return {
            "fixed_atoms": self.fixed_atoms,
            "grafted_atoms": self.grafted_atoms,
            "elapsed_s": round(self.elapsed_s, 3),
            "fragments": [
                {
                    **{k: f[k] for k in ("fragment_id", "residues", "targets", "attempts", "conformers")},
                    "anchor_rmsd": f["chosen"]["anchor_rmsd"],
                    "clash_score": f["chosen"]["clash_score"],
                    "energy": f["chosen"].get("energy"),
                    "flags": f["chosen"]["flags"],
                    "retried": f.get("retried", False),
                }
                for f in self.fragments
            ],
            "minimization": self.minimization,
            "validation_passed": None if self.validation is None else self.validation["passed"],
            "retries": list(self.retries),
            "warnings": len(self.warnings),
        }


@dataclass
class _FragmentState:
    spec: FragmentSpec
    frag: Fragment
    labels: List[str]
    graft_set: set
    cands: List[Candidate]          # sorted by score
    chosen: int
    entry: Dict[str, Any]

    def next_acceptable(self) -> Optional[int]:
        return next((i for i in range(self.chosen + 1, len(self.cands)) if self.cands[i].acceptable), None)


def heavy_atom_frame(rd_mol_h: Chem.Mol) -> Chem.Mol:
    """Heavy-atom copy whose indices equal those of ``rd_mol_h`` (hydrogens must come last)."""
    n_heavy = sum(1 for a in rd_mol_h.GetAtoms() if a.GetAtomicNum() > 1)
    if any(rd_mol_h.GetAtomWithIdx(i).GetAtomicNum() == 1 for i in range(n_heavy)):
        raise ValueError("local rebuild needs the hydrogens after the heavy atoms")
    heavy = Chem.RemoveAllHs(rd_mol_h)
    if heavy.GetNumAtoms() != n_heavy:
        raise ValueError("unexpected atoms removed with the hydrogens")
    heavy.RemoveAllConformers()
    return heavy


def add_hydrogens_like(rd_mol_h: Chem.Mol, heavy: Chem.Mol) -> Chem.Mol:
    """``rd_mol_h`` (names, residue info, protonation kept) with heavy coordinates from ``heavy``
    and hydrogens placed by ``AddHs(addCoords=True)``, matched per parent heavy atom."""
    placed = Chem.AddHs(heavy, addCoords=True)
    pos = placed.GetConformer().GetPositions()

    def by_parent(mol: Chem.Mol) -> Dict[int, List[int]]:
        out: Dict[int, List[int]] = {}
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() == 1 and atom.GetDegree() == 1:
                out.setdefault(atom.GetNeighbors()[0].GetIdx(), []).append(atom.GetIdx())
        return out

    src, dst = by_parent(placed), by_parent(rd_mol_h)
    out = Chem.Mol(rd_mol_h)
    out.RemoveAllConformers()
    conf = Chem.Conformer(out.GetNumAtoms())
    conf.Set3D(True)
    for i in range(heavy.GetNumAtoms()):
        conf.SetAtomPosition(i, heavy.GetConformer().GetAtomPosition(i))
    for parent, hs in dst.items():
        src_hs = src.get(parent, [])
        if len(src_hs) != len(hs):
            raise ValueError(f"hydrogen count differs on atom {parent}: {len(hs)} vs {len(src_hs)}")
        for a, b in zip(hs, src_hs):
            conf.SetAtomPosition(a, pos[b].tolist())
    out.AddConformer(conf, assignId=True)
    return out


def _labels(plan: RebuildPlan, residues: List[int]) -> List[str]:
    by_g = {u.global_index: u for u in plan.units}
    return [by_g[g].label for g in residues]


def _fail(spec: FragmentSpec, labels: List[str], reason: str, message: str, **details: Any) -> FragmentRebuildError:
    return FragmentRebuildError(
        f"Fragment {spec.fragment_id} ({labels[0]}–{labels[-1]}): {message}",
        reason=reason, fragment_id=spec.fragment_id, details=details,
    )


def _candidates_summary(cands: List[Candidate]) -> Dict[str, Any]:
    rmsd = [c.anchor_rmsd for c in cands]
    clash = [c.clash_score for c in cands]
    energy = [c.energy for c in cands if c.energy is not None]
    return {
        "n": len(cands),
        "acceptable": sum(1 for c in cands if c.acceptable),
        "anchor_rmsd": [round(min(rmsd), 4), round(max(rmsd), 4)],
        "clash_score": [round(min(clash), 4), round(max(clash), 4)],
        "energy": [round(min(energy), 3), round(max(energy), 3)] if energy else None,
    }


def _carbonyl_carbon(mol: Chem.Mol, idx: int) -> bool:
    atom = mol.GetAtomWithIdx(idx)
    return atom.GetAtomicNum() == 6 and any(
        b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(atom).GetAtomicNum() == 8
        for b in atom.GetBonds()
    )


def _omega_end(mol: Chem.Mol, unit: ResidueUnit, link: int, neighbours: Sequence[int]) -> Optional[int]:
    """CA of ``unit`` when bonded to the link atom, else its first heavy non-oxygen neighbour."""
    ca = unit.backbone.get("CA")
    if ca is not None and mol.GetBondBetweenAtoms(int(ca), int(link)) is not None:
        return int(ca)
    return next((int(a) for a in neighbours if mol.GetAtomWithIdx(int(a)).GetAtomicNum() != 8), None)


def peptide_bonds(
    mol: Chem.Mol, units: Sequence[ResidueUnit], fixed: Dict[int, Any],
) -> Tuple[List[Dict[str, Any]], Dict[Tuple[int, int, int, int], float]]:
    """Amide links between residues (C=O of one unit bonded to the N link of another, including a
    head-to-tail closure) as ``check_omegas`` inputs, with the template ω of the bonds whose four
    atoms are all fixed on the template."""
    by_atom = {a: u for u in units for a in u.atom_indices}
    bonds: List[Dict[str, Any]] = []
    template: Dict[Tuple[int, int, int, int], float] = {}
    for u in units:
        c = u.c_link
        if c is None or not _carbonyl_carbon(mol, c):
            continue
        for nb in mol.GetAtomWithIdx(c).GetNeighbors():
            n = nb.GetIdx()
            v = by_atom.get(n)
            if v is None or v is u or v.n_link != n or nb.GetAtomicNum() != 7:
                continue
            ca1 = _omega_end(mol, u, c, u.c_link_neighbours)
            ca2 = _omega_end(mol, v, n, v.n_link_neighbours)
            if ca1 is None or ca2 is None:
                continue
            quad = (ca1, int(c), int(n), ca2)
            tertiary = sum(1 for x in nb.GetNeighbors() if x.GetAtomicNum() > 1) >= 3
            bonds.append({"atoms": quad, "residue": f"{u.label}-{v.label}", "tertiary_n": tertiary})
            if all(a in fixed for a in quad):
                template[quad] = dihedral_deg(*(fixed[a] for a in quad))
    return bonds, template


def validate_structure(
    reference: Chem.Mol,
    mol3d: Chem.Mol,
    *,
    bonds: List[Dict[str, Any]],
    template_omegas: Dict[Tuple[int, int, int, int], float],
    restrained: Dict[int, Any],
    resolved: ResolvedOptions,
) -> List[CheckResult]:
    """The checks of plan §4.8 on the minimised structure."""
    tpl = resolved.options.template
    return [
        check_stereo(reference, mol3d),
        check_omegas(mol3d, bonds, template_omegas, tpl.omega_tolerance_deg),
        check_clashes(mol3d, factor=tpl.clash_factor, severe_factor=tpl.severe_clash_factor),
        check_template_rmsd(mol3d, restrained, tolerance=resolved.options.minimization.restraint_tolerance),
    ]


def _failing_fragments(errors: Sequence[CheckResult], states: Sequence[_FragmentState]) -> List[str]:
    """Fragments whose grafted atoms appear in the error-level findings, in plan order."""
    atoms = {a for c in errors for a in c.atoms}
    return [st.spec.fragment_id for st in states if atoms & st.graft_set]


def _emit(progress: Optional[ProgressCallback], event: Dict[str, Any]) -> None:
    if progress is not None:
        try:
            progress({"pipeline_mode": MODE, **event})
        except Exception:
            pass


def run_local_rebuild(
    rd_mol_h: Chem.Mol,
    plan: RebuildPlan,
    resolved: ResolvedOptions,
    *,
    force_trans_amides: bool,
    embed_log: Optional[EmbedLog] = None,
    progress: Optional[ProgressCallback] = None,
) -> LocalRebuildResult:
    """Run mode A on ``rd_mol_h`` (protonated, explicit Hs after the heavy atoms; heavy indices are
    those of the plan). Raises ``RebuildPlanError`` or ``FragmentRebuildError``; with
    ``template.on_fragment_failure="warn"`` a structure that fails validation is returned with
    its failed checks and ``warnings``."""
    if plan.mode != MODE:
        raise ValueError(f"the rebuild plan routes to {plan.mode!r}, not {MODE!r}")
    if plan.blocking:
        first = plan.errors[0]
        raise RebuildPlanError(first.get("message", first.get("code", "blocking rebuild plan")),
                               reason=first.get("code", "blocking"), details={"errors": list(plan.errors)})

    t0 = time.monotonic()
    tpl = resolved.options.template
    emb = resolved.options.embedding
    mini = resolved.options.minimization
    warn_only = tpl.on_fragment_failure == "warn"
    track = resolved.options.logging.track_failures
    use_macrocycle_14config = bool(getattr(rdDistGeom, emb.method)().useMacrocycle14config)

    heavy = heavy_atom_frame(rd_mol_h)
    ctx = GraftContext(heavy, stereo_reference=graph_stereo(heavy))
    restrained: Dict[int, Any] = {}
    for unit in plan.units:
        for idx, xyz in unit.fixed_coords().items():
            ctx.set_position(idx, xyz)
            restrained[idx] = xyz
    fixed = set(ctx.placed)
    residue_atoms = {u.global_index: list(u.atom_indices) for u in plan.units}
    seed_source = legacy_seed if emb.random_seed < 0 else fixed_seeds(emb.random_seed)
    n_calls = 0
    results: List[Dict[str, Any]] = []
    states: List[_FragmentState] = []
    warnings: List[Dict[str, Any]] = []
    grafted_total = 0

    for k, spec in enumerate(plan.fragments, start=1):
        labels = _labels(plan, spec.residue_indices)
        frag: Fragment = extract_fragment(heavy, spec, residue_atoms=residue_atoms)
        graft_set = graft_atoms_for(frag, residue_atoms, tpl.graft_scope)
        n_atoms = frag.mol.GetNumAtoms()
        timeout_s = effective_timeout_s(emb, n_atoms)

        # Flatten fully anchored sp2 centres (template noise), else ETKDG rejects every attempt.
        coord_map, shifts = planarize_trigonal_anchors(frag.mol, frag.coord_map)
        anchor_points = planarize_trigonal_anchors(frag.mol, frag.anchor_points)[0]
        if shifts and embed_log is not None:
            embed_log.notice("anchors_planarized", fragment_id=spec.fragment_id, n_atoms=len(shifts),
                             max_shift=round(max(shifts.values()), 3))

        bounds_mat = None
        if tpl.template_bounds and force_trans_amides and len(anchor_points) >= 2:
            bounds_mat, info = template_bounds(frag.mol, anchor_points,
                                               use_macrocycle_14config=use_macrocycle_14config)
            if embed_log is not None:
                embed_log.notice("template_bounds", fragment_id=spec.fragment_id, **info)

        conf_ids: List[int] = []
        attempts = 0
        n_confs = tpl.n_fragment_conformers
        for attempt in range(tpl.fragment_attempts):
            if emb.time_budget_s is not None and time.monotonic() - t0 > emb.time_budget_s:
                if embed_log is not None:
                    embed_log.notice("time_budget_exhausted", fragment_id=spec.fragment_id,
                                     time_budget_s=emb.time_budget_s)
                break
            seed = seed_source(n_calls)
            n_calls += 1
            attempts += 1
            params = build_embed_params(
                emb, seed=seed, coord_map=coord_map or None, bounds_mat=bounds_mat,
                force_trans_amides=force_trans_amides, timeout_s=timeout_s, track_failures=track,
            )
            call_ctx = EmbedCallContext(
                mode=MODE, stage="fragment", legacy_mode="coordmap" if frag.coord_map else "no_coordmap",
                iteration=attempt + 1, total_iterations=tpl.fragment_attempts,
                fragment_id=spec.fragment_id, residue_range=[labels[0], labels[-1]],
                anchors_used=len(frag.coord_map), anchors_total=len(frag.coord_map),
                bounds_hash=bounds_digest(bounds_mat),
                progress_payload={
                    "current": attempt + 1, "total": tpl.fragment_attempts, "seed": seed,
                    "fragment_index": k, "n_fragments": len(plan.fragments),
                },
            )
            conf_ids = run_embed_call(
                frag.mol, params, num_confs=n_confs, ctx=call_ctx, log=embed_log,
                progress=progress, embedding_start_t=t0, coord_map_size=len(frag.coord_map),
            )
            if conf_ids:
                break
            # A multi-conformer call that returns nothing has in practice run out of time, and RDKit
            # then drops every conformer of the call: ask for half as many next time (decision Q27).
            if n_confs > 1 and attempt + 1 < tpl.fragment_attempts:
                reduced = max(1, n_confs // 2)
                if embed_log is not None:
                    embed_log.notice("fragment_conformers_reduced", fragment_id=spec.fragment_id,
                                     attempt=attempt + 1, from_conformers=n_confs, to_conformers=reduced)
                n_confs = reduced
        if not conf_ids:
            raise _fail(spec, labels, "embedding_failed",
                        f"no conformer after {attempts} embedding attempt(s)", attempts=attempts)

        cands = place_candidates(frag, conf_ids)
        energy = None
        if mini.enabled:
            energy = ContextEnergy(ctx, frag, graft_set, [c.conf_id for c in cands],
                                   force_field=mini.force_field, steps=mini.context_minimize_steps)
        for cand in cands:
            score_in_context(ctx, frag, cand, graft_set, clash_factor=tpl.clash_factor, energy=energy)
        cands.sort(key=lambda c: c.score)
        best = cands[0]
        if not best.acceptable and not warn_only:
            raise _fail(spec, labels, "stereo_mismatch",
                        f"every conformer ({len(cands)}) inverts a stereocentre",
                        stereo_mismatches=best.stereo_mismatches)
        graft(ctx, frag, best.conf_id, graft_set)
        grafted_total += len(graft_set)

        entry = {
            "type": "fragment_result",
            "fragment_id": spec.fragment_id,
            "residues": labels,
            "targets": _labels(plan, spec.target_residues),
            "n_atoms": n_atoms,
            "n_heavy": frag.n_heavy,
            "anchors": len(frag.anchor_points),
            "cut_atoms": len(frag.cut_atoms),
            "caps": [{key: c[key] for key in ("cap", "side", "residue", "reason")} for c in frag.caps],
            "attempts": attempts,
            "conformers": len(conf_ids),
            "graft_scope": tpl.graft_scope,
            "grafted_atoms": len(graft_set),
            "context_atoms": len(energy.atoms) if energy is not None else None,
            "context_force_field": energy.used_force_field if energy is not None else None,
            "chosen": best.to_dict(),
            "candidates": _candidates_summary(cands),
        }
        results.append(entry)
        states.append(_FragmentState(spec, frag, labels, graft_set, cands, 0, entry))
        if embed_log is not None:
            embed_log.add(entry)
        _emit(progress, {"stage": "embedding", "fragment_id": spec.fragment_id,
                         "message": f"Fragment {k}/{len(plan.fragments)} rebuilt ({labels[0]}–{labels[-1]})"})

    unplaced = sorted(set(range(heavy.GetNumAtoms())) - ctx.placed)
    if unplaced:
        names = [plan.atom_labels.get(a, str(a)) for a in unplaced]
        raise FragmentRebuildError(
            f"{len(unplaced)} atom(s) have neither template coordinates nor a rebuilt position: "
            + ", ".join(names[:10]) + ("…" if len(names) > 10 else ""),
            reason="unplaced_atoms", details={"atoms": names},
        )

    bonds, template_omegas = peptide_bonds(heavy, plan.units, restrained)
    retries: List[str] = []
    for round_ in (1, 2):
        out = add_hydrogens_like(rd_mol_h, ctx.mol)
        _emit(progress, {"stage": "minimization", "message": "Minimising with template restraints"})
        mres = minimize_with_position_restraints(out, restrained, mini)
        if embed_log is not None:
            embed_log.add({**mres.to_entry(), "round": round_})
        _emit(progress, {"stage": "validation", "message": "Validating the structure"})
        checks = validate_structure(rd_mol_h, out, bonds=bonds, template_omegas=template_omegas,
                                    restrained=restrained, resolved=resolved)
        errors = [c for c in checks if c.is_error]
        failing = _failing_fragments(errors, states)
        if embed_log is not None:
            embed_log.add({"type": "validation", "scope": "final", "round": round_,
                           "passed": not errors, "checks": [c.to_dict() for c in checks],
                           "failing_fragments": failing})
        if not errors or round_ == 2:
            break
        retry = [st for st in states if st.spec.fragment_id in failing and st.next_acceptable() is not None]
        if not retry:
            break
        for st in retry:
            prev = st.cands[st.chosen]
            st.chosen = st.next_acceptable()
            chosen = st.cands[st.chosen]
            graft(ctx, st.frag, chosen.conf_id, st.graft_set)
            st.entry["chosen"] = chosen.to_dict()
            st.entry["retried"] = True
            retries.append(st.spec.fragment_id)
            if embed_log is not None:
                embed_log.add({"type": "fragment_retry", "fragment_id": st.spec.fragment_id,
                               "reason": "validation_failed", "checks": [c.name for c in errors],
                               "previous": prev.to_dict(), "chosen": chosen.to_dict()})

    if mres.skipped and mres.fallback_reason != "disabled":
        warnings.append({"code": "minimization_skipped", "reason": mres.fallback_reason,
                         "message": "No force field has parameters for this molecule; the structure is not minimised."})
        if embed_log is not None:
            embed_log.notice("minimization_skipped", reason=mres.fallback_reason)
    validation = {"passed": not errors, "round": round_, "checks": [c.to_dict() for c in checks]}
    if errors:
        names = [c.name for c in errors]
        first = next((st for st in states if st.spec.fragment_id in failing), None)
        where = (f"Fragment {first.spec.fragment_id} ({first.labels[0]}–{first.labels[-1]})"
                 if first is not None else "Rebuilt structure")
        message = f"{where}: validation failed ({', '.join(names)})"
        if not warn_only:
            raise FragmentRebuildError(
                message, reason="validation_failed",
                fragment_id=first.spec.fragment_id if first is not None else None,
                details={"checks": [c.to_dict() for c in errors], "failing_fragments": failing,
                         "retries": retries},
            )
        warnings.append({"code": "validation_failed", "checks": names, "fragments": failing,
                         "message": message})

    result = LocalRebuildResult(mol=out, fragments=results, fixed_atoms=len(fixed),
                                grafted_atoms=grafted_total, elapsed_s=time.monotonic() - t0,
                                validation=validation, minimization=mres.to_dict(),
                                warnings=warnings, retries=retries)
    if embed_log is not None:
        embed_log.notice("local_rebuild_done", **result.summary())
    return result

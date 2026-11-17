"""Local rebuild (mode A, plan §4.1): keep the template coordinates of unchanged residues and
rebuild only the edited ones, fragment by fragment.

Steps (PR 8): heavy-atom frame (0), template coordinates of every fixed atom (2), for each
fragment of the rebuild plan: extraction, embedding with the anchors as coordMap, placement on
the template, scoring in context and grafting (4), then hydrogens with ``addCoords=True`` (5).
Restrained minimisation and validation (steps 6-7) come in PR 9. The result is already in the
template frame, so the final alignment of step 8 is not needed.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Optional

from rdkit import Chem
from rdkit.Chem import rdDistGeom

from app.lib.embedding.bounds import bounds_digest, template_bounds
from app.lib.embedding.failures import EmbedLog
from app.lib.embedding.fragments import Fragment, extract_fragment
from app.lib.embedding.graft import (
    Candidate,
    GraftContext,
    graft,
    graft_atoms_for,
    place_candidates,
    score_in_context,
)
from app.lib.embedding.options import ResolvedOptions, effective_timeout_s
from app.lib.embedding.params import build_embed_params
from app.lib.embedding.rebuild_plan import FragmentSpec, RebuildPlan
from app.lib.embedding.runner import EmbedCallContext, run_embed_call
from app.lib.embedding.schedule import fixed_seeds, legacy_seed
from app.lib.embedding.validate import graph_stereo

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
                    "flags": f["chosen"]["flags"],
                }
                for f in self.fragments
            ],
        }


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
    return {
        "n": len(cands),
        "acceptable": sum(1 for c in cands if c.acceptable),
        "anchor_rmsd": [round(min(rmsd), 4), round(max(rmsd), 4)],
        "clash_score": [round(min(clash), 4), round(max(clash), 4)],
    }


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
    those of the plan). Raises ``RebuildPlanError`` or ``FragmentRebuildError``."""
    if plan.mode != MODE:
        raise ValueError(f"the rebuild plan routes to {plan.mode!r}, not {MODE!r}")
    if plan.blocking:
        first = plan.errors[0]
        raise RebuildPlanError(first.get("message", first.get("code", "blocking rebuild plan")),
                               reason=first.get("code", "blocking"), details={"errors": list(plan.errors)})

    t0 = time.monotonic()
    tpl = resolved.options.template
    emb = resolved.options.embedding
    track = resolved.options.logging.track_failures
    use_macrocycle_14config = bool(getattr(rdDistGeom, emb.method)().useMacrocycle14config)

    heavy = heavy_atom_frame(rd_mol_h)
    ctx = GraftContext(heavy, stereo_reference=graph_stereo(heavy))
    for unit in plan.units:
        for idx, xyz in unit.fixed_coords().items():
            ctx.set_position(idx, xyz)
    fixed = set(ctx.placed)
    residue_atoms = {u.global_index: list(u.atom_indices) for u in plan.units}
    seed_source = legacy_seed if emb.random_seed < 0 else fixed_seeds(emb.random_seed)
    n_calls = 0
    results: List[Dict[str, Any]] = []
    grafted_total = 0

    for k, spec in enumerate(plan.fragments, start=1):
        labels = _labels(plan, spec.residue_indices)
        frag: Fragment = extract_fragment(heavy, spec, residue_atoms=residue_atoms)
        graft_set = graft_atoms_for(frag, residue_atoms, tpl.graft_scope)
        n_atoms = frag.mol.GetNumAtoms()
        timeout_s = effective_timeout_s(emb, n_atoms)

        bounds_mat = None
        if tpl.template_bounds and force_trans_amides and len(frag.anchor_points) >= 2:
            bounds_mat, info = template_bounds(frag.mol, frag.anchor_points,
                                               use_macrocycle_14config=use_macrocycle_14config)
            if embed_log is not None:
                embed_log.notice("template_bounds", fragment_id=spec.fragment_id, **info)

        conf_ids: List[int] = []
        attempts = 0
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
                emb, seed=seed, coord_map=frag.coord_map or None, bounds_mat=bounds_mat,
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
                frag.mol, params, num_confs=tpl.n_fragment_conformers, ctx=call_ctx, log=embed_log,
                progress=progress, embedding_start_t=t0, coord_map_size=len(frag.coord_map),
            )
            if conf_ids:
                break
        if not conf_ids:
            raise _fail(spec, labels, "embedding_failed",
                        f"no conformer after {attempts} embedding attempt(s)", attempts=attempts)

        cands = place_candidates(frag, conf_ids)
        for cand in cands:
            score_in_context(ctx, frag, cand, graft_set, clash_factor=tpl.clash_factor)
        cands.sort(key=lambda c: c.score)
        best = cands[0]
        if not best.acceptable:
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
            "chosen": best.to_dict(),
            "candidates": _candidates_summary(cands),
        }
        results.append(entry)
        if embed_log is not None:
            embed_log.add(entry)
        if progress is not None:
            try:
                progress({"stage": "embedding", "pipeline_mode": MODE, "fragment_id": spec.fragment_id,
                          "message": f"Fragment {k}/{len(plan.fragments)} rebuilt ({labels[0]}–{labels[-1]})"})
            except Exception:
                pass

    unplaced = sorted(set(range(heavy.GetNumAtoms())) - ctx.placed)
    if unplaced:
        names = [plan.atom_labels.get(a, str(a)) for a in unplaced]
        raise FragmentRebuildError(
            f"{len(unplaced)} atom(s) have neither template coordinates nor a rebuilt position: "
            + ", ".join(names[:10]) + ("…" if len(names) > 10 else ""),
            reason="unplaced_atoms", details={"atoms": names},
        )

    out = add_hydrogens_like(rd_mol_h, ctx.mol)
    result = LocalRebuildResult(mol=out, fragments=results, fixed_atoms=len(fixed),
                                grafted_atoms=grafted_total, elapsed_s=time.monotonic() - t0)
    if embed_log is not None:
        embed_log.notice("local_rebuild_done", **result.summary())
    return result

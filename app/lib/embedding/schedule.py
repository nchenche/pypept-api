"""Iterative attempt schedules (ported from ``iterative_embed`` / ``embed_with_iterative_coordmap``).

The order of random draws is unchanged (per attempt: one ``random.sample`` per coordMap, then
one ``random.randrange`` for the seed), so a seeded run gives the same result as before.
New: one log entry per call, a fresh ``EmbedParameters`` per call (``make_params``), optional
deterministic seeds, a wall-time budget, and the opt-in per-attempt debug mode (plan §7.4).
"""

from __future__ import annotations

import random
import time
from dataclasses import dataclass, replace
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

from rdkit import Chem
from rdkit.Chem import rdDistGeom
from rdkit.Geometry import Point3D

from app.lib.embedding.failures import EmbedLog
from app.lib.embedding.runner import EmbedCallContext, ProgressCallback, run_embed_call

CoordMap = Dict[int, Point3D]
# make_params(seed, coord_map or None, embed_fragments_separately) -> parameters for one call
ParamsFactory = Callable[[int, Optional[CoordMap], bool], rdDistGeom.EmbedParameters]
SeedSource = Callable[[int], int]
# accept(mol, conf_id) -> None if the conformer is acceptable, else details of the rejection
AcceptCheck = Callable[[Chem.Mol, int], Optional[Dict[str, Any]]]

DEFAULT_COORDMAP_SCHEDULE: List[Tuple[float, int]] = [(0.8, 10), (0.6, 10), (0.5, 30)]
DEFAULT_ITERATIVE_SCHEDULE: List[Tuple[float, int]] = [(1.0, 10), (0.8, 10), (0.6, 10), (0.5, 30)]


def legacy_seed(_k: int) -> int:
    return random.randrange(1, 2**31)


def fixed_seeds(base: int) -> SeedSource:
    return lambda k: (base + k) % 2**31


@dataclass
class DebugSettings:
    """Opt-in per-attempt diagnostics: single-iteration calls with consecutive seeds."""

    max_calls: int = 20
    used_calls: int = 0

    def remaining(self) -> int:
        return max(0, self.max_calls - self.used_calls)


def mutating_params_factory(params: rdDistGeom.EmbedParameters) -> ParamsFactory:
    """Former behaviour for callers that pass one ``EmbedParameters`` object: mutate it per attempt."""

    def make(seed: int, coord_map: Optional[CoordMap], separately: bool) -> rdDistGeom.EmbedParameters:
        if coord_map is not None:
            params.SetCoordMap(coord_map)
        params.randomSeed = seed
        params.embedFragmentsSeparately = separately
        return params

    return make


class _Runner:
    def __init__(self, mol, *, make_params, num_confs, ctx_base, log, progress, time_budget_s, debug,
                 accept=None):
        self.accept = accept
        self.mol = mol
        self.make_params = make_params
        self.num_confs = num_confs
        self.ctx_base = ctx_base
        self.log = log
        self.progress = progress
        self.time_budget_s = time_budget_s
        self.debug = debug
        self.start_t = time.monotonic()
        # embedFragmentsSeparately is False only when there are multiple fragments (former behaviour).
        n_fragments = len(Chem.GetMolFrags(mol, asMols=False, sanitizeFrags=False))
        self.separately = not (n_fragments > 1)

    def budget_exhausted(self) -> bool:
        if self.time_budget_s is None or time.monotonic() - self.start_t < self.time_budget_s:
            return False
        if self.log is not None:
            self.log.notice("budget_exhausted", time_budget_s=self.time_budget_s,
                            elapsed_s=round(time.monotonic() - self.start_t, 3))
        return True

    def attempt(self, seed: int, coord_map: Optional[CoordMap], ctx: EmbedCallContext) -> bool:
        if self.debug is not None and self.num_confs == 1 and self.debug.remaining() > 0:
            return self._debug_attempt(seed, coord_map, ctx)
        params = self.make_params(seed, coord_map, self.separately)
        ids = run_embed_call(
            self.mol, params, num_confs=self.num_confs, ctx=ctx, log=self.log, progress=self.progress,
            embedding_start_t=self.start_t, coord_map_size=len(coord_map) if coord_map else None,
        )
        return len(ids) >= self.num_confs and self._accepted(ids, seed, ctx)

    def _accepted(self, conf_ids: List[int], seed: int, ctx: EmbedCallContext) -> bool:
        """Post-embedding check (e.g. stereo); a rejected attempt counts as failed and is logged."""
        if self.accept is None:
            return True
        for cid in conf_ids:
            details = self.accept(self.mol, cid)
            if details:
                if self.log is not None:
                    self.log.notice("attempt_rejected", iteration=ctx.iteration, seed=int(seed), conf_id=int(cid),
                                    **details)
                return False
        return True

    def _debug_attempt(self, seed: int, coord_map: Optional[CoordMap], ctx: EmbedCallContext) -> bool:
        """Replace one attempt by single-iteration calls (seed, seed+1, ...) to see each failure cause."""
        probe = self.make_params(seed, coord_map, self.separately)
        original_max_iterations = probe.maxIterations
        budget = original_max_iterations or 10 * self.mol.GetNumAtoms()
        try:
            for j in range(budget):
                if self.debug.remaining() <= 0:
                    probe.maxIterations = original_max_iterations
                    return self.attempt(seed + j, coord_map, ctx)
                params = self.make_params((seed + j) % 2**31, coord_map, self.separately)
                params.maxIterations = 1
                self.debug.used_calls += 1
                ids = run_embed_call(
                    self.mol, params, num_confs=1, ctx=replace(ctx, stage="debug_attempt"), log=self.log,
                    progress=self.progress, embedding_start_t=self.start_t,
                    coord_map_size=len(coord_map) if coord_map else None,
                )
                if ids and self._accepted(ids, (seed + j) % 2**31, ctx):
                    return True
                if self.budget_exhausted():
                    return False
            return False
        finally:
            # A shared (mutated) parameter object must not keep maxIterations = 1.
            probe.maxIterations = original_max_iterations


def embed_without_coord_map(
    mol: Chem.Mol,
    *,
    make_params: ParamsFactory,
    schedule: Sequence[Tuple[float, int]],
    num_confs: int = 1,
    ctx_base: Optional[EmbedCallContext] = None,
    log: Optional[EmbedLog] = None,
    progress: Optional[ProgressCallback] = None,
    seed_source: SeedSource = legacy_seed,
    time_budget_s: Optional[float] = None,
    debug: Optional[DebugSettings] = None,
    accept: Optional[AcceptCheck] = None,
) -> bool:
    """Retry with new seeds; the schedule only sets the number of attempts (sum of counts, or 10)."""
    ctx_base = ctx_base or EmbedCallContext()
    run = _Runner(mol, make_params=make_params, num_confs=num_confs, ctx_base=ctx_base, log=log,
                  progress=progress, time_budget_s=time_budget_s, debug=debug, accept=accept)
    total_attempts = sum(attempts for _, attempts in schedule) or 10
    for attempt in range(total_attempts):
        if run.budget_exhausted():
            return False
        seed = seed_source(attempt)
        payload = {
            "current": attempt + 1, "total": int(total_attempts),
            "attempt_index": attempt + 1, "total_attempts": int(total_attempts), "seed": int(seed),
        }
        ctx = replace(ctx_base, legacy_mode="no_coordmap", iteration=attempt + 1,
                      total_iterations=int(total_attempts), progress_payload=payload)
        if run.attempt(seed, None, ctx):
            return True
    return False


def embed_with_coord_maps(
    mol: Chem.Mol,
    coord_maps: List[CoordMap],
    *,
    make_params: ParamsFactory,
    schedule: Sequence[Tuple[float, int]],
    num_confs: int = 1,
    ctx_base: Optional[EmbedCallContext] = None,
    log: Optional[EmbedLog] = None,
    progress: Optional[ProgressCallback] = None,
    seed_source: SeedSource = legacy_seed,
    time_budget_s: Optional[float] = None,
    debug: Optional[DebugSettings] = None,
    accept: Optional[AcceptCheck] = None,
) -> bool:
    """Per (ratio, attempts): keep a random subset of each coordMap's anchors, embed with a new seed."""
    ctx_base = ctx_base or EmbedCallContext()
    run = _Runner(mol, make_params=make_params, num_confs=num_confs, ctx_base=ctx_base, log=log,
                  progress=progress, time_budget_s=time_budget_s, debug=debug, accept=accept)
    anchors_total = len(set().union(*(set(cmap.keys()) for cmap in coord_maps)))
    total_attempts = sum(attempts for _, attempts in schedule) or 0
    attempt_index = 0
    for mapping_ratio, attempts in schedule:
        if not (0.0 < mapping_ratio <= 1.0):
            continue
        for _attempt in range(attempts):
            if run.budget_exhausted():
                return False
            attempt_index += 1
            combined: CoordMap = {}
            for cmap in coord_maps:
                n_select = max(1, int(len(cmap) * mapping_ratio))
                for key in random.sample(list(cmap.keys()), k=min(n_select, len(cmap))):
                    combined[key] = cmap[key]
            seed = seed_source(attempt_index - 1)
            anchors_used = len(combined)
            payload = {
                "current": int(attempt_index), "total": int(total_attempts),
                "attempt_index": int(attempt_index), "total_attempts": int(total_attempts),
                "mapping_ratio": float(mapping_ratio), "mapping_ratio_pct": int(round(float(mapping_ratio) * 100.0)),
                "anchors_used": int(anchors_used), "anchors_total": int(anchors_total),
                "anchors_kept_pct": float(anchors_used) / float(anchors_total) if anchors_total > 0 else None,
                "seed": int(seed),
            }
            ctx = replace(ctx_base, legacy_mode="coordmap", iteration=attempt_index,
                          total_iterations=int(total_attempts), anchors_used=anchors_used,
                          anchors_total=anchors_total, mapping_ratio=float(mapping_ratio), progress_payload=payload)
            if run.attempt(seed, combined, ctx):
                return True
    return False

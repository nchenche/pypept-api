"""Run one RDKit embedding call with timing, live progress and failure tracking (plan §7.1).

Progress events keep the keys emitted by the former loops (``stage``, ``mode`` =
``coordmap``/``no_coordmap``, ``state``, ``current``/``total``, ``seed``, ``timeout_s``,
``elapsed_s``, ...) and add ``pipeline_mode``, ``iteration``, ``fragment_id``, ``call_seq``,
``outcome`` and ``failure_counts_last``. RDKit exposes no progress callback to Python, so a
ticker thread reports elapsed time once per second while a call runs.
"""

from __future__ import annotations

import hashlib
import json
import threading
import time
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Optional

from rdkit import Chem
from rdkit.Chem import AllChem, rdDistGeom

from app.lib.embedding.capabilities import BOUNDS_INCONSISTENT, WALL_TIMEOUT, failure_counts, get_capabilities
from app.lib.embedding.failures import EmbedCallRecord, EmbedLog

ProgressCallback = Callable[[Dict[str, Any]], None]


@dataclass
class EmbedCallContext:
    mode: str = "no_template"              # pipeline mode, recorded in the log
    stage: str = "embedding"               # embedding | ss_preset | fragment | debug_attempt
    legacy_mode: Optional[str] = None      # "coordmap" | "no_coordmap": former progress "mode" value
    iteration: Optional[int] = None
    total_iterations: Optional[int] = None
    fragment_id: Optional[str] = None
    residue_range: Optional[List[str]] = None
    anchors_used: Optional[int] = None
    anchors_total: Optional[int] = None
    mapping_ratio: Optional[float] = None
    bounds_hash: Optional[str] = None
    progress_payload: Dict[str, Any] = field(default_factory=dict)  # former per-attempt progress keys


def params_hash(params: rdDistGeom.EmbedParameters, *, coord_map_size: Optional[int] = None,
                bounds_hash: Optional[str] = None) -> str:
    """Hash of every parameter value except the seed, plus restraint descriptors."""
    attrs: Dict[str, Any] = {}
    for name in dir(params):
        if name.startswith("_") or name == "randomSeed":
            continue
        value = getattr(params, name)
        if not callable(value):
            attrs[name] = value
    blob = json.dumps({"params": attrs, "coord_map_size": coord_map_size, "bounds": bounds_hash},
                      sort_keys=True, default=str)
    return hashlib.sha256(blob.encode()).hexdigest()[:12]


def _safe(progress: Optional[ProgressCallback], evt: Dict[str, Any]) -> None:
    if progress is None:
        return
    try:
        progress(evt)
    except Exception:
        # Never let UI/reporting failures break embedding.
        pass


def run_embed_call(
    mol: Chem.Mol,
    params: rdDistGeom.EmbedParameters,
    *,
    num_confs: int = 1,
    ctx: Optional[EmbedCallContext] = None,
    log: Optional[EmbedLog] = None,
    progress: Optional[ProgressCallback] = None,
    embedding_start_t: Optional[float] = None,
    coord_map_size: Optional[int] = None,
) -> List[int]:
    """Embed ``mol`` once (``EmbedMultipleConfs`` when ``num_confs > 1``); return the conformer ids."""
    ctx = ctx or EmbedCallContext()
    embedding_start_t = embedding_start_t if embedding_start_t is not None else time.monotonic()
    timeout_s = getattr(params, "timeout", None)
    try:
        timeout_s = float(timeout_s) if timeout_s is not None else None
    except Exception:
        timeout_s = None
    emit = progress is not None and ctx.legacy_mode is not None

    def _event(state: str, **extra: Any) -> Dict[str, Any]:
        return {
            "stage": "embedding",
            "mode": ctx.legacy_mode,
            "state": state,
            **ctx.progress_payload,
            "timeout_s": timeout_s,
            "attempt_timeout_s": timeout_s,
            "embedding_elapsed_total_s": float(time.monotonic() - embedding_start_t),
            "pipeline_mode": ctx.mode,
            "iteration": ctx.iteration,
            "fragment_id": ctx.fragment_id,
            **extra,
        }

    if emit:
        _safe(progress, _event("starting", elapsed_s=0.0, attempt_elapsed_s=0.0))

    stop_evt = threading.Event()
    start_t = time.monotonic()

    def _ticker() -> None:
        while not stop_evt.wait(1.0):
            elapsed = time.monotonic() - start_t
            _safe(progress, _event(
                "running", elapsed_s=float(elapsed), attempt_elapsed_s=float(elapsed),
                remaining_s=float(max(0.0, timeout_s - elapsed)),
                timeout_ratio=float(min(1.0, elapsed / timeout_s)),
            ))

    ticker = None
    if emit and timeout_s is not None and timeout_s > 0:
        ticker = threading.Thread(target=_ticker, daemon=True)
        ticker.start()

    conf_ids: List[int] = []
    try:
        if num_confs > 1:
            # A timed-out call returns [-1] and adds no conformer (RDKit 2025.09).
            conf_ids = [int(c) for c in AllChem.EmbedMultipleConfs(mol, numConfs=num_confs, params=params)
                        if c >= 0]
        else:
            cid = AllChem.EmbedMolecule(mol, params)
            conf_ids = [cid] if cid >= 0 else []
    finally:
        stop_evt.set()
        if ticker is not None:
            ticker.join(timeout=0.2)
        elapsed = time.monotonic() - start_t

        tracked = bool(getattr(params, "trackFailures", False))
        counts = failure_counts(params) if tracked else {}
        obtained = len(conf_ids)
        outcome = "success" if obtained >= num_confs else ("partial" if obtained else "failed")
        synthetic = None
        caps = get_capabilities()
        if outcome == "failed":
            if not caps.has_exceeded_timeout_cause and timeout_s and elapsed >= timeout_s:
                synthetic = WALL_TIMEOUT
            elif tracked and not counts:
                synthetic = BOUNDS_INCONSISTENT

        entry = None
        if log is not None:
            entry = log.record_call(EmbedCallRecord(
                mode=ctx.mode, stage=ctx.stage, num_atoms=mol.GetNumAtoms(),
                conformers_requested=num_confs, conformers_obtained=obtained, elapsed_s=round(elapsed, 3),
                outcome=outcome, seed=int(params.randomSeed), iteration=ctx.iteration,
                total_iterations=ctx.total_iterations, fragment_id=ctx.fragment_id,
                residue_range=ctx.residue_range, anchors_used=ctx.anchors_used, anchors_total=ctx.anchors_total,
                mapping_ratio=ctx.mapping_ratio, max_iterations=int(params.maxIterations),
                timeout_s=timeout_s, timeout_enforced=caps.has_timeout, failure_counts=counts,
                synthetic_cause=synthetic,
                params_hash=params_hash(params, coord_map_size=coord_map_size, bounds_hash=ctx.bounds_hash),
            ))
        if emit:
            _safe(progress, _event(
                "finished", elapsed_s=float(elapsed), attempt_elapsed_s=float(elapsed),
                success=obtained >= num_confs, outcome=outcome, failure_counts_last=counts,
                synthetic_cause=synthetic, call_seq=entry["seq"] if entry else None,
            ))
    return conf_ids

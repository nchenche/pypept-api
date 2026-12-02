"""The single factory for RDKit ``EmbedParameters``.

Every embedding call of the application builds its parameters here, from resolved
``EmbeddingOptions``. A fresh object is created per call: ``EmbedParameters`` cannot be
copied, and the former code mutated one shared object across attempts.
"""

from __future__ import annotations

import math
from typing import Any, Dict, Optional

import numpy as np
from rdkit.Chem import rdDistGeom
from rdkit.Geometry import Point3D

from app.lib.embedding.capabilities import get_capabilities
from app.lib.embedding.options import (
    ETKDGV3_DEFAULTS,
    LEGACY_DEFAULT_SEED,
    METHODS,
    EmbeddingOptions,
)

_REQUIRED = (
    "method", "max_iterations", "use_random_coords", "force_trans_amides", "enforce_chirality",
    "use_exp_torsion_angle_prefs", "use_basic_knowledge", "use_small_ring_torsions", "use_macrocycle_torsions",
    "ignore_smoothing_failures", "num_threads", "prune_rms_thresh", "box_size_mult",
)


def embedding_options(values: Dict[str, Any]) -> EmbeddingOptions:
    """``EmbeddingOptions`` from a plain dict of resolved values (e.g. ``ETKDGV3_DEFAULTS``)."""
    return EmbeddingOptions(**{k: v for k, v in values.items() if k in EmbeddingOptions.__dataclass_fields__})


def resolve_force_trans_amides(value: str, *, template_has_cis: Optional[bool] = None) -> bool:
    if value == "true":
        return True
    if value == "false":
        return False
    if value == "auto":
        if template_has_cis is None:
            raise ValueError("force_trans_amides='auto' needs to know whether the template has a cis peptide bond")
        return not template_has_cis
    raise ValueError(f"invalid force_trans_amides value {value!r}")


def build_embed_params(
    emb: EmbeddingOptions,
    *,
    seed: Optional[int] = None,
    coord_map: Optional[Dict[int, Point3D]] = None,
    bounds_mat: Optional[np.ndarray] = None,
    force_trans_amides: Optional[bool] = None,
    embed_fragments_separately: Optional[bool] = None,
    timeout_s: Optional[float] = None,
    track_failures: bool = True,
) -> rdDistGeom.EmbedParameters:
    """Create a new ``EmbedParameters`` with every option set explicitly.

    ``seed`` overrides ``emb.random_seed`` (the attempt loops draw one seed per call).
    ``force_trans_amides`` must be given when ``emb.force_trans_amides == "auto"``.
    ``timeout_s`` overrides ``emb.timeout_s`` and is required when the latter is ``None``
    (automatic, see ``effective_timeout_s``); it is only applied when the installed RDKit
    supports it. ``bounds_mat`` must already be smoothed.
    """
    missing = [name for name in _REQUIRED if getattr(emb, name) is None]
    if missing:
        raise ValueError(f"unresolved embedding options: {', '.join(missing)}")
    if emb.method not in METHODS:
        raise ValueError(f"unknown embedding method {emb.method!r}")

    params = getattr(rdDistGeom, emb.method)()
    if seed is None:
        seed = emb.random_seed if emb.random_seed >= 0 else LEGACY_DEFAULT_SEED
    params.randomSeed = int(seed)
    params.maxIterations = int(emb.max_iterations)
    params.useRandomCoords = bool(emb.use_random_coords)
    params.enforceChirality = bool(emb.enforce_chirality)
    params.useExpTorsionAnglePrefs = bool(emb.use_exp_torsion_angle_prefs)
    params.useBasicKnowledge = bool(emb.use_basic_knowledge)
    params.useSmallRingTorsions = bool(emb.use_small_ring_torsions)
    params.useMacrocycleTorsions = bool(emb.use_macrocycle_torsions)
    params.ignoreSmoothingFailures = bool(emb.ignore_smoothing_failures)
    params.numThreads = int(emb.num_threads)
    params.pruneRmsThresh = float(emb.prune_rms_thresh)
    params.boxSizeMult = float(emb.box_size_mult)
    params.forceTransAmides = (
        force_trans_amides if force_trans_amides is not None else resolve_force_trans_amides(emb.force_trans_amides)
    )
    params.trackFailures = bool(track_failures)
    params.verbose = False
    if embed_fragments_separately is not None:
        params.embedFragmentsSeparately = bool(embed_fragments_separately)

    timeout = emb.timeout_s if timeout_s is None else timeout_s
    if timeout is None:
        raise ValueError("automatic timeout: pass timeout_s=effective_timeout_s(options, n_atoms)")
    if get_capabilities().has_timeout:
        params.timeout = int(math.ceil(timeout))

    if coord_map:
        params.SetCoordMap(coord_map)
    if bounds_mat is not None:
        params.SetBoundsMat(bounds_mat)
    return params


def etkdgv3_defaults(**overrides: Any) -> EmbeddingOptions:
    """Resolved options equal to a plain ``ETKDGv3()`` (plus ``overrides``)."""
    return embedding_options({**ETKDGV3_DEFAULTS, **overrides})

"""Feature detection for the installed RDKit distance-geometry API.

RDKit's ``EmbedParameters`` changed across releases:

- ``timeout`` exists from 2024.09. Before that, assigning it is silently accepted
  by Boost.Python and has no effect.
- ``EmbedFailureCauses.EXCEEDED_TIMEOUT`` exists from 2025.09.
- From 2025.03, assigning an unknown attribute raises ``AttributeError``.
- No release exposes a progress callback to Python.

``GetFailureCounts()`` is reset at the start of every ``EmbedMolecule`` /
``EmbedMultipleConfs`` call, so the values read after a call are per-call values.
A call rejected during bounds (triangle) smoothing returns -1 with all counts at
zero; callers record it as the synthetic cause :data:`BOUNDS_INCONSISTENT`.
These facts are locked by ``tests/test_embedding_capabilities.py``.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from functools import lru_cache
from typing import Any, Dict, Tuple

import rdkit
from rdkit.Chem import rdDistGeom

BOUNDS_INCONSISTENT = "BOUNDS_INCONSISTENT"
WALL_TIMEOUT = "WALL_TIMEOUT"
EXCEEDED_TIMEOUT = "EXCEEDED_TIMEOUT"

_UNKNOWN_ATTR_PROBE = "_pepedit_capability_probe"


@dataclass(frozen=True)
class RDKitCapabilities:
    version: str
    has_timeout: bool
    failure_causes: Tuple[str, ...]
    has_exceeded_timeout_cause: bool
    has_progress_callback: bool
    strict_param_attributes: bool

    def to_dict(self) -> Dict[str, Any]:
        data = asdict(self)
        data["failure_causes"] = list(self.failure_causes)
        return data


def _cause_name(value: Any) -> str:
    name = getattr(value, "name", None)
    return str(name) if name else str(value).rsplit(".", 1)[-1]


def _failure_cause_names() -> Tuple[str, ...]:
    enum = getattr(rdDistGeom, "EmbedFailureCauses", None)
    values = getattr(enum, "values", None)
    if not values:
        return ()
    return tuple(_cause_name(values[i]) for i in sorted(values))


def _has_progress_callback(params: rdDistGeom.EmbedParameters) -> bool:
    names = list(dir(params)) + list(dir(rdDistGeom))
    return any("callback" in n.lower() or "progress" in n.lower() for n in names)


def _strict_param_attributes() -> bool:
    params = rdDistGeom.ETKDGv3()
    try:
        setattr(params, _UNKNOWN_ATTR_PROBE, 1)
    except AttributeError:
        return True
    return False


@lru_cache(maxsize=1)
def get_capabilities() -> RDKitCapabilities:
    params = rdDistGeom.ETKDGv3()
    causes = _failure_cause_names()
    return RDKitCapabilities(
        version=rdkit.__version__,
        has_timeout=hasattr(params, "timeout"),
        failure_causes=causes,
        has_exceeded_timeout_cause=EXCEEDED_TIMEOUT in causes,
        has_progress_callback=_has_progress_callback(params),
        strict_param_attributes=_strict_param_attributes(),
    )


def failure_counts(params: rdDistGeom.EmbedParameters, *, nonzero_only: bool = True) -> Dict[str, int]:
    """Failure counts of the last embedding call made with ``params``, keyed by cause name.

    Requires ``params.trackFailures = True`` before the call. Without a tracked call,
    RDKit returns an empty vector and this returns ``{}`` (or all zeros when
    ``nonzero_only`` is False).
    """
    names = get_capabilities().failure_causes
    counts = list(params.GetFailureCounts()) or [0] * len(names)
    out: Dict[str, int] = {}
    for idx, count in enumerate(counts):
        name = names[idx] if idx < len(names) else f"CAUSE_{idx}"
        if count or not nonzero_only:
            out[name] = int(count)
    return out

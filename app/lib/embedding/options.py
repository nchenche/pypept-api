"""Conformer-generation options: single source of truth (defaults, ranges, presets, JSON schema).

Resolution order, recorded per field in ``ResolvedOptions.sources``:

1. mode defaults (``MODE_EMBEDDING_DEFAULTS``) and dataclass defaults;
2. preset (``PRESETS``);
3. legacy request keys (``embed_params`` incl. camelCase aliases, ``mapping_ratios``, ``num_confs``);
4. explicit ``embedding_options`` sent by the client.

The ``no_template`` defaults reproduce the values in effect before the refactor, including the
three keys that were declared but never applied (``num_threads``, ``use_basic_knowledge``,
``ignore_smoothing_failures``): they keep the RDKit defaults unless a client sets them.
See docs/dev/embedding-refactor-plan.md (§3).
"""

from __future__ import annotations

import copy
import hashlib
import json
import os
from dataclasses import MISSING, asdict, dataclass, field, fields
from typing import Any, Dict, List, Literal, Optional, Tuple

SCHEMA_VERSION = 1
MODES: Tuple[str, ...] = ("no_template", "global_restrained", "local_rebuild")
METHODS: Tuple[str, ...] = ("ETKDGv3", "srETKDGv3", "ETKDGv2", "KDG")
SS_METHODS: Tuple[str, ...] = ("legacy", "ideal_segments")
PRESET_NAMES: Tuple[str, ...] = ("fast", "default", "thorough", "custom")
MAX_TIME_BUDGET_S = 1740.0  # Celery soft time limit (1800 s) minus a safety margin
LEGACY_DEFAULT_SEED = 0xF00D  # seed set by the former set_parameters before the loops override it
AUTO_TIMEOUT_PER_ATOM_S = 0.2
AUTO_TIMEOUT_MIN_S = 30.0
AUTO_TIMEOUT_MAX_S = 300.0

Mode = Literal["no_template", "global_restrained", "local_rebuild"]


class OptionsValidationError(ValueError):
    """Raised with every problem found; ``errors`` is ``[{"path", "message"}]``."""

    def __init__(self, errors: List[Dict[str, str]]):
        self.errors = errors
        super().__init__("; ".join(f"{e['path']}: {e['message']}" for e in errors))


def opt(
    default: Any,
    *,
    kind: str,
    minimum: float | None = None,
    maximum: float | None = None,
    enum: Tuple[Any, ...] | None = None,
    nullable: bool = False,
    advanced: bool = False,
    help: str = "",
    unit: str | None = None,
    modes: Tuple[str, ...] = MODES,
    min_rdkit: str | None = None,
):
    meta = {
        "kind": kind, "minimum": minimum, "maximum": maximum, "enum": enum, "nullable": nullable,
        "advanced": advanced, "help": help, "unit": unit, "modes": modes, "min_rdkit": min_rdkit,
    }
    if isinstance(default, (list, dict)):
        return field(default_factory=lambda: copy.deepcopy(default), metadata=meta)
    return field(default=default, metadata=meta)


_EMB = ("no_template", "global_restrained", "local_rebuild")
_TPL = ("global_restrained", "local_rebuild")
_A = ("local_rebuild",)
_B = ("global_restrained",)


@dataclass
class EmbeddingOptions:
    """RDKit distance-geometry settings. ``None`` means "mode default" until resolved."""

    method: Optional[str] = opt(None, kind="string", enum=METHODS, nullable=True,
                                help="Distance-geometry variant.")
    random_seed: int = opt(-1, kind="integer", minimum=-1, maximum=2**31 - 1, advanced=True,
                           help="-1: random seeds (logged); >= 0: deterministic seeds base + k.")
    max_iterations: Optional[int] = opt(None, kind="integer", minimum=0, maximum=100000, nullable=True,
                                        advanced=True, help="Embedding attempts per call; 0 = RDKit default (10 x atoms).")
    timeout_s: Optional[float] = opt(None, kind="number", minimum=0, maximum=600, nullable=True, unit="s",
                                     min_rdkit="2024.09",
                                     help="Time limit of one RDKit call; 0 = none; null = automatic "
                                          "(clamp(0.2 s x atoms, 30, 300) x timeout_scale).")
    timeout_scale: float = opt(1.0, kind="number", minimum=0.1, maximum=10.0, advanced=True,
                               help="Multiplies the automatic timeout (when timeout_s is null).")
    use_random_coords: Optional[bool] = opt(None, kind="boolean", nullable=True, advanced=True,
                                            help="Start from random coordinates instead of eigenvector embedding.")
    force_trans_amides: Optional[str] = opt(None, kind="string", enum=("auto", "true", "false"), nullable=True,
                                            advanced=True, help="auto: false if the template has a cis peptide bond.")
    enforce_chirality: Optional[bool] = opt(None, kind="boolean", nullable=True, advanced=True)
    use_exp_torsion_angle_prefs: Optional[bool] = opt(None, kind="boolean", nullable=True, advanced=True)
    use_basic_knowledge: Optional[bool] = opt(None, kind="boolean", nullable=True, advanced=True)
    use_small_ring_torsions: Optional[bool] = opt(None, kind="boolean", nullable=True, advanced=True)
    use_macrocycle_torsions: Optional[bool] = opt(None, kind="boolean", nullable=True, advanced=True)
    ignore_smoothing_failures: Optional[bool] = opt(None, kind="boolean", nullable=True, advanced=True)
    num_threads: Optional[int] = opt(None, kind="integer", minimum=0, maximum=256, nullable=True, advanced=True,
                                     help="0 = all cores. Only used when several conformers are requested.")
    prune_rms_thresh: Optional[float] = opt(None, kind="number", minimum=-1, maximum=10, nullable=True,
                                            advanced=True, unit="Å")
    box_size_mult: Optional[float] = opt(None, kind="number", minimum=0.5, maximum=10, nullable=True, advanced=True)
    num_conformers: Optional[int] = opt(None, kind="integer", minimum=1, maximum=50, nullable=True, advanced=True,
                                        modes=("no_template", "global_restrained"))
    attempt_schedule: Optional[List[List[float]]] = opt(
        None, kind="schedule", nullable=True, advanced=True, modes=("no_template", "global_restrained"),
        help="[[anchor ratio, attempts], ...]: anchors kept per attempt and number of attempts.")
    time_budget_s: Optional[float] = opt(None, kind="number", minimum=1, maximum=MAX_TIME_BUDGET_S, nullable=True,
                                         advanced=True, unit="s", help="Stop scheduling new attempts after this time.")
    ss_method: str = opt("ideal_segments", kind="string", enum=SS_METHODS, modes=("no_template",),
                         help="Secondary-structure constraints. ideal_segments (default): ideal-geometry "
                              "helix/strand segments, coil left free, no pregeneration; segments that cannot be "
                              "held (e.g. inside a short disulfide loop) are dropped with a notice. legacy: set "
                              "φ/ψ on a pregenerated conformer and anchor the whole backbone.")
    ss_bounds_tolerance: float = opt(0.25, kind="number", minimum=0.05, maximum=2.0, advanced=True, unit="Å",
                                     modes=("no_template",),
                                     help="ideal_segments: atom-pair distances inside a segment are held within "
                                          "this tolerance of the ideal geometry.")


@dataclass
class TemplateOptions:
    template_mode: str = opt("local_rebuild", kind="string", enum=("local_rebuild", "global_restrained"), modes=_TPL)
    flank_size: int = opt(2, kind="integer", minimum=0, maximum=6, modes=_A, unit="residues")
    anchor_atom_set: str = opt("backbone", kind="string", enum=("backbone", "backbone_cb", "flank_heavy"),
                               advanced=True, modes=_A)
    restraint_mode: str = opt("coordmap", kind="string", enum=("coordmap", "bounds_tolerance"),
                              advanced=True, modes=_B)
    template_bounds: bool = opt(True, kind="boolean", advanced=True, modes=_TPL,
                                help="Widen distance bounds to contain the template distances.")
    bounds_tolerance: float = opt(0.3, kind="number", minimum=0.05, maximum=2.0, advanced=True, unit="Å", modes=_B)
    fallback_to_local_rebuild: bool = opt(True, kind="boolean", advanced=True, modes=_B)
    reject_stereo_mismatch: bool = opt(True, kind="boolean", advanced=True, modes=_B,
                                       help="Reject an embedded structure whose stereocentres differ from the "
                                            "input and try the next attempt.")
    on_fragment_failure: str = opt("fail", kind="string", enum=("fail", "fallback_global", "warn"),
                                   advanced=True, modes=_A)
    n_fragment_conformers: int = opt(10, kind="integer", minimum=1, maximum=100, modes=_A)
    fragment_attempts: int = opt(3, kind="integer", minimum=1, maximum=20, advanced=True, modes=_A)
    graft_scope: str = opt("targets", kind="string", enum=("targets", "window"), advanced=True, modes=_A)
    max_rebuild_fraction: float = opt(0.6, kind="number", minimum=0.0, maximum=1.0, advanced=True, modes=_A)
    clash_factor: float = opt(0.7, kind="number", minimum=0.3, maximum=1.0, advanced=True, modes=_A)
    severe_clash_factor: float = opt(0.5, kind="number", minimum=0.2, maximum=1.0, advanced=True, modes=_A)
    omega_tolerance_deg: float = opt(30.0, kind="number", minimum=5.0, maximum=90.0, advanced=True,
                                     unit="°", modes=_A)


@dataclass
class MinimizationOptions:
    enabled: bool = opt(True, kind="boolean", modes=_A)
    force_field: str = opt("MMFF94", kind="string", enum=("MMFF94", "MMFF94s", "UFF"), modes=_A)
    restraint_tolerance: float = opt(0.3, kind="number", minimum=0.0, maximum=2.0, unit="Å", advanced=True, modes=_A)
    restraint_force_constant: float = opt(1000.0, kind="number", minimum=1.0, maximum=10000.0,
                                          unit="kcal/mol/Å²", advanced=True, modes=_A)
    max_iterations: int = opt(2000, kind="integer", minimum=0, maximum=100000, advanced=True, modes=_A)
    context_minimize_steps: int = opt(200, kind="integer", minimum=0, maximum=10000, advanced=True, modes=_A)


@dataclass
class LoggingOptions:
    track_failures: bool = opt(True, kind="boolean", advanced=True)
    debug_per_attempt: bool = opt(False, kind="boolean", advanced=True,
                                  help="One RDKit call per attempt to report each failure cause (slow).")
    debug_max_calls: int = opt(20, kind="integer", minimum=1, maximum=5000, advanced=True,
                               help="Each call is a full attempt (15-40 s for 20-30-mers): keep this small.")


@dataclass
class ConformerOptions:
    schema_version: int = SCHEMA_VERSION
    preset: str = "default"
    embedding: EmbeddingOptions = field(default_factory=EmbeddingOptions)
    template: TemplateOptions = field(default_factory=TemplateOptions)
    minimization: MinimizationOptions = field(default_factory=MinimizationOptions)
    logging: LoggingOptions = field(default_factory=LoggingOptions)


SECTIONS: Dict[str, type] = {
    "embedding": EmbeddingOptions,
    "template": TemplateOptions,
    "minimization": MinimizationOptions,
    "logging": LoggingOptions,
}

LEGACY_ATTEMPT_SCHEDULE: List[List[float]] = [[1.0, 10], [0.9, 10], [0.8, 20], [0.5, 50]]

# Values in effect before the refactor (set_parameters applied only method, seed, useRandomCoords,
# enforceChirality, trackFailures and timeout; everything else stayed at the ETKDGv3 defaults).
LEGACY_EMBEDDING: Dict[str, Any] = {
    "method": "ETKDGv3",
    "max_iterations": 0,
    "timeout_s": 50.0,
    "use_random_coords": True,
    "force_trans_amides": "true",
    "enforce_chirality": False,
    "use_exp_torsion_angle_prefs": True,
    "use_basic_knowledge": True,
    "use_small_ring_torsions": False,
    "use_macrocycle_torsions": True,
    "ignore_smoothing_failures": False,
    "num_threads": 1,
    "prune_rms_thresh": -1.0,
    "box_size_mult": 2.0,
    "num_conformers": 1,
    "attempt_schedule": LEGACY_ATTEMPT_SCHEDULE,
    "time_budget_s": None,
}

# Plain ETKDGv3() defaults (used where the former code built ETKDGv3() directly).
ETKDGV3_DEFAULTS: Dict[str, Any] = {
    **LEGACY_EMBEDDING,
    "timeout_s": 0.0,
    "use_random_coords": False,
    "enforce_chirality": True,
    "attempt_schedule": None,
}


def _half_cpu_count() -> int:
    return max(1, (os.cpu_count() or 2) // 2)


MODE_EMBEDDING_DEFAULTS: Dict[str, Dict[str, Any]] = {
    # Former values, except the per-call timeout, which now scales with molecule size (decision Q16).
    "no_template": {**LEGACY_EMBEDDING, "timeout_s": None},
    # Improved global restrained embedding (plan §5): fail fast, cis/trans amides from the
    # template, size-aware timeout, wall-time budget.
    "global_restrained": {
        **LEGACY_EMBEDDING,
        "max_iterations": 200,
        "timeout_s": None,
        "force_trans_amides": "auto",
        # RDKit's chirality enforcement made long restrained embeddings fail (benchmark after PR 6);
        # stereo is checked after embedding instead (template.reject_stereo_mismatch).
        "enforce_chirality": False,
        "attempt_schedule": [[1.0, 3], [0.8, 3], [0.5, 4]],
        "time_budget_s": 1500.0,
    },
    "local_rebuild": {
        **LEGACY_EMBEDDING,
        # Size-aware per call (fragment atoms); a call that returns nothing is retried with half
        # as many conformers (decision Q27).
        "timeout_s": None,
        "force_trans_amides": "auto",
        # As in mode B (PR 6): RDKit's enforcement rejected every attempt on large fragments with a
        # D-residue (FINAL_CHIRAL_BOUNDS); candidates are checked for stereo after embedding instead.
        "enforce_chirality": False,
        "num_threads": None,  # resolved to half of the CPU cores (decision Q8)
        "prune_rms_thresh": 0.5,
        "attempt_schedule": None,
        "time_budget_s": 1500.0,
    },
}

# Sections are applied in every mode; "embedding_by_mode" only in the named mode
# (presets never change the no-template embedding).
PRESETS: Dict[str, Dict[str, Dict[str, Any]]] = {
    "fast": {
        "template": {"flank_size": 1, "n_fragment_conformers": 4, "fragment_attempts": 2},
        "minimization": {"max_iterations": 500},
        "embedding_by_mode": {"global_restrained": {"max_iterations": 50, "timeout_scale": 0.5}},
    },
    "default": {},
    "thorough": {
        "template": {"flank_size": 3, "n_fragment_conformers": 30, "fragment_attempts": 5},
        "minimization": {"max_iterations": 5000},
        "embedding_by_mode": {"global_restrained": {"max_iterations": 1000, "timeout_scale": 2.0}},
    },
    "custom": {},
}

# Legacy `embed_params` keys (snake_case and the camelCase aliases accepted by the unmerged
# feature/add-mapping-for-embed-params-from-client branch) -> embedding option.
LEGACY_KEY_MAP: Dict[str, str] = {
    "use_random_coords": "use_random_coords", "useRandomCoords": "use_random_coords",
    "timeout": "timeout_s",
    "enforce_chirality": "enforce_chirality", "enforceChirality": "enforce_chirality",
    "ignore_smoothing_failures": "ignore_smoothing_failures", "ignoreSmoothingFailures": "ignore_smoothing_failures",
    "num_threads": "num_threads", "numThreads": "num_threads",
    "use_basic_knowledge": "use_basic_knowledge", "useBasicKnowledge": "use_basic_knowledge",
    "random_seed": "random_seed", "randomSeed": "random_seed",
    "max_iterations": "max_iterations", "maxIterations": "max_iterations",
    "method": "method",
}
LEGACY_IGNORED_KEYS = ("track_failures", "trackFailures", "verbose")


@dataclass(frozen=True)
class ResolvedOptions:
    mode: str
    options: ConformerOptions
    fingerprint: str
    sources: Dict[str, str]
    notices: Tuple[Dict[str, Any], ...] = ()

    def to_dict(self) -> Dict[str, Any]:
        return {
            "mode": self.mode,
            "options": to_dict(self.options),
            "fingerprint": self.fingerprint,
            "sources": dict(self.sources),
            "notices": [dict(n) for n in self.notices],
        }


# ---------------------------------------------------------------------------
# dict <-> dataclass with validation
# ---------------------------------------------------------------------------

def to_dict(options: ConformerOptions) -> Dict[str, Any]:
    return asdict(options)


def _check_value(value: Any, meta: Dict[str, Any], path: str, errors: List[Dict[str, str]]) -> Any:
    if value is None:
        if not meta["nullable"]:
            errors.append({"path": path, "message": "must not be null"})
        return value
    kind = meta["kind"]
    if kind == "boolean":
        if not isinstance(value, bool):
            errors.append({"path": path, "message": "must be a boolean"})
        return value
    if kind == "integer":
        if isinstance(value, bool) or not isinstance(value, int):
            if isinstance(value, float) and value.is_integer():
                value = int(value)
            else:
                errors.append({"path": path, "message": "must be an integer"})
                return value
    elif kind == "number":
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            errors.append({"path": path, "message": "must be a number"})
            return value
        value = float(value)
    elif kind == "string":
        if not isinstance(value, str):
            errors.append({"path": path, "message": "must be a string"})
            return value
    elif kind == "schedule":
        return _check_schedule(value, path, errors)
    if meta["enum"] is not None and value not in meta["enum"]:
        errors.append({"path": path, "message": f"must be one of {list(meta['enum'])}"})
    if meta["minimum"] is not None and value < meta["minimum"]:
        errors.append({"path": path, "message": f"must be >= {meta['minimum']}"})
    if meta["maximum"] is not None and value > meta["maximum"]:
        errors.append({"path": path, "message": f"must be <= {meta['maximum']}"})
    return value


def _check_schedule(value: Any, path: str, errors: List[Dict[str, str]]) -> Any:
    if not isinstance(value, (list, tuple)) or not 1 <= len(value) <= 20:
        errors.append({"path": path, "message": "must be a list of 1 to 20 [ratio, attempts] pairs"})
        return value
    out: List[List[float]] = []
    for i, pair in enumerate(value):
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            errors.append({"path": f"{path}[{i}]", "message": "must be a [ratio, attempts] pair"})
            continue
        ratio, attempts = pair
        if isinstance(ratio, bool) or not isinstance(ratio, (int, float)) or not 0.0 < ratio <= 1.0:
            errors.append({"path": f"{path}[{i}][0]", "message": "ratio must be in (0, 1]"})
            continue
        if isinstance(attempts, bool) or not isinstance(attempts, (int, float)) or int(attempts) != attempts \
                or not 1 <= attempts <= 1000:
            errors.append({"path": f"{path}[{i}][1]", "message": "attempts must be an integer in [1, 1000]"})
            continue
        out.append([float(ratio), int(attempts)])
    return out


def _section_from_dict(cls: type, data: Any, path: str, errors: List[Dict[str, str]]):
    if not isinstance(data, dict):
        errors.append({"path": path, "message": "must be an object"})
        return cls()
    known = {f.name: f for f in fields(cls)}
    for key in data:
        if key not in known:
            errors.append({"path": f"{path}.{key}", "message": "unknown option"})
    kwargs = {}
    for name, f in known.items():
        if name in data:
            kwargs[name] = _check_value(data[name], f.metadata, f"{path}.{name}", errors)
    return cls(**kwargs)


def from_dict(data: Dict[str, Any] | None) -> ConformerOptions:
    """Build and validate a full ``ConformerOptions`` from a (possibly partial) dict."""
    data = dict(data or {})
    errors: List[Dict[str, str]] = []
    for key in data:
        if key not in ("schema_version", "preset", *SECTIONS):
            errors.append({"path": key, "message": "unknown option"})
    version = data.get("schema_version", SCHEMA_VERSION)
    if version != SCHEMA_VERSION:
        errors.append({"path": "schema_version", "message": f"unsupported version (expected {SCHEMA_VERSION})"})
    preset = data.get("preset", "default")
    if preset not in PRESET_NAMES:
        errors.append({"path": "preset", "message": f"must be one of {list(PRESET_NAMES)}"})
    sections = {
        name: _section_from_dict(cls, data.get(name, {}), name, errors) for name, cls in SECTIONS.items()
    }
    options = ConformerOptions(schema_version=SCHEMA_VERSION, preset=preset, **sections)
    errors.extend(_cross_field_errors(options))
    if errors:
        raise OptionsValidationError(errors)
    return options


def _cross_field_errors(options: ConformerOptions) -> List[Dict[str, str]]:
    errors = []
    t = options.template
    if t.severe_clash_factor >= t.clash_factor:
        errors.append({"path": "template.severe_clash_factor", "message": "must be lower than template.clash_factor"})
    return errors


# ---------------------------------------------------------------------------
# Resolution
# ---------------------------------------------------------------------------

def _deep_merge(base: Dict[str, Any], overrides: Dict[str, Any], sources: Dict[str, str], label: str) -> None:
    for key, value in overrides.items():
        if isinstance(value, dict) and isinstance(base.get(key), dict):
            for sub_key, sub_value in value.items():
                base[key][sub_key] = copy.deepcopy(sub_value)
                sources[f"{key}.{sub_key}"] = label
        else:
            base[key] = copy.deepcopy(value)
            sources[key] = label


def _method_name(value: Any) -> Any:
    """Legacy callers passed RDKit factories (e.g. ``AllChem.ETKDGv3``); map them back to names."""
    if callable(value):
        return getattr(value, "__name__", value)
    return value


def legacy_overrides(
    embed_params: Dict[str, Any] | None,
    *,
    mapping_ratios: Any = None,
    num_confs: Any = None,
) -> Tuple[Dict[str, Any], List[Dict[str, Any]], List[Dict[str, str]]]:
    """Translate legacy request keys into ``{"embedding": {...}}`` overrides, notices and errors."""
    emb: Dict[str, Any] = {}
    notices: List[Dict[str, Any]] = []
    errors: List[Dict[str, str]] = []
    for key, value in (embed_params or {}).items():
        if key in LEGACY_KEY_MAP:
            target = LEGACY_KEY_MAP[key]
            emb[target] = _method_name(value) if target == "method" else value
        elif key in LEGACY_IGNORED_KEYS:
            notices.append({"code": "legacy_param_ignored", "key": key,
                            "reason": "failure tracking is controlled by logging.track_failures"
                            if "rack" in key else "not applicable"})
        elif key == "custom_bounds":
            if value is not None:
                errors.append({"path": "embed_params.custom_bounds", "message": "is no longer supported"})
        else:
            errors.append({"path": f"embed_params.{key}", "message": "unknown option"})
    if mapping_ratios is not None:
        emb["attempt_schedule"] = [list(pair) if isinstance(pair, (list, tuple)) else pair for pair in mapping_ratios]
    if num_confs is not None:
        emb["num_conformers"] = num_confs
    return ({"embedding": emb} if emb else {}), notices, errors


def options_fingerprint(mode: str, options: ConformerOptions) -> str:
    data = to_dict(options)
    data["embedding"].pop("random_seed", None)
    blob = json.dumps({"mode": mode, "options": data}, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(blob.encode()).hexdigest()[:12]


def resolve_options(
    raw: Dict[str, Any] | None = None,
    *,
    mode: str,
    embed_params: Dict[str, Any] | None = None,
    mapping_ratios: Any = None,
    num_confs: Any = None,
) -> ResolvedOptions:
    """Merge mode defaults, preset, legacy keys and explicit options; validate everything."""
    if mode not in MODES:
        raise ValueError(f"unknown mode {mode!r}")
    raw = copy.deepcopy(raw or {})
    errors: List[Dict[str, str]] = []
    if not isinstance(raw, dict):
        raise OptionsValidationError([{"path": "embedding_options", "message": "must be an object"}])

    data = to_dict(ConformerOptions())
    sources: Dict[str, str] = {}
    for key, value in MODE_EMBEDDING_DEFAULTS[mode].items():
        data["embedding"][key] = copy.deepcopy(value)
    if mode == "local_rebuild" and data["embedding"]["num_threads"] is None:
        data["embedding"]["num_threads"] = _half_cpu_count()

    preset = raw.get("preset", "default")
    data["preset"] = preset
    if preset in PRESETS:
        sections = {k: v for k, v in PRESETS[preset].items() if k != "embedding_by_mode"}
        _deep_merge(data, sections, sources, "preset")
        by_mode = PRESETS[preset].get("embedding_by_mode", {}).get(mode)
        if by_mode:
            _deep_merge(data, {"embedding": by_mode}, sources, "preset")

    legacy, notices, legacy_errors = legacy_overrides(embed_params, mapping_ratios=mapping_ratios, num_confs=num_confs)
    errors.extend(legacy_errors)
    _deep_merge(data, legacy, sources, "legacy_embed_params")

    _deep_merge(data, {k: v for k, v in raw.items() if k != "preset"}, sources, "user")

    try:
        options = from_dict(data)
    except OptionsValidationError as exc:
        errors.extend(exc.errors)
        options = None
    if errors:
        raise OptionsValidationError(errors)

    unresolved = [f.name for f in fields(EmbeddingOptions)
                  if getattr(options.embedding, f.name) is None and f.name not in OPTIONAL_EMBEDDING_FIELDS]
    if unresolved:
        raise OptionsValidationError([{"path": f"embedding.{n}", "message": "has no default for this mode"}
                                      for n in unresolved])
    for path in _all_paths():
        sources.setdefault(path, "default")
    return ResolvedOptions(mode=mode, options=options, fingerprint=options_fingerprint(mode, options),
                           sources=dict(sorted(sources.items())), notices=tuple(notices))


# Embedding fields that may stay null after resolution (null timeout_s = automatic).
OPTIONAL_EMBEDDING_FIELDS = ("attempt_schedule", "time_budget_s", "timeout_s")


def auto_timeout_s(n_atoms: int, scale: float = 1.0) -> float:
    """Size-aware per-call timeout: clamp(0.2 s x atoms, 30, 300) x scale (findings §1.3 #16, #18)."""
    base = min(AUTO_TIMEOUT_MAX_S, max(AUTO_TIMEOUT_MIN_S, AUTO_TIMEOUT_PER_ATOM_S * n_atoms))
    return round(min(600.0, max(5.0, base * scale)), 1)


def effective_timeout_s(emb: EmbeddingOptions, n_atoms: int) -> float:
    """``emb.timeout_s`` if set, else the automatic value for a molecule of ``n_atoms`` atoms."""
    return float(emb.timeout_s) if emb.timeout_s is not None else auto_timeout_s(n_atoms, emb.timeout_scale)


def _all_paths() -> List[str]:
    return [f"{name}.{f.name}" for name, cls in SECTIONS.items() for f in fields(cls)]


# ---------------------------------------------------------------------------
# JSON schema
# ---------------------------------------------------------------------------

_JSON_TYPES = {"boolean": "boolean", "integer": "integer", "number": "number", "string": "string"}


def _field_schema(f) -> Dict[str, Any]:
    meta = f.metadata
    kind = meta["kind"]
    if kind == "schedule":
        schema: Dict[str, Any] = {
            "type": "array", "minItems": 1, "maxItems": 20,
            "items": {"type": "array", "prefixItems": [
                {"type": "number", "exclusiveMinimum": 0, "maximum": 1},
                {"type": "integer", "minimum": 1, "maximum": 1000},
            ], "minItems": 2, "maxItems": 2},
        }
    else:
        schema = {"type": _JSON_TYPES[kind]}
        if meta["enum"] is not None:
            schema["enum"] = list(meta["enum"])
        if meta["minimum"] is not None:
            schema["minimum"] = meta["minimum"]
        if meta["maximum"] is not None:
            schema["maximum"] = meta["maximum"]
    if meta["nullable"]:
        schema["type"] = [schema["type"], "null"]
        if "enum" in schema:
            schema["enum"] = schema["enum"] + [None]
    default = f.default if f.default is not MISSING else f.default_factory()
    schema["default"] = default
    if meta["help"]:
        schema["description"] = meta["help"]
    schema["x-advanced"] = meta["advanced"]
    schema["x-modes"] = list(meta["modes"])
    if meta["unit"]:
        schema["x-unit"] = meta["unit"]
    if meta["min_rdkit"]:
        schema["x-requires-rdkit"] = meta["min_rdkit"]
    return schema


def json_schema() -> Dict[str, Any]:
    properties: Dict[str, Any] = {
        "schema_version": {"const": SCHEMA_VERSION},
        "preset": {"enum": list(PRESET_NAMES), "default": "default"},
    }
    for name, cls in SECTIONS.items():
        properties[name] = {
            "type": "object",
            "properties": {f.name: _field_schema(f) for f in fields(cls)},
            "additionalProperties": False,
        }
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$id": f"pepedit/conformer-options/v{SCHEMA_VERSION}",
        "type": "object",
        "properties": properties,
        "additionalProperties": False,
    }


def mode_defaults() -> Dict[str, Dict[str, Any]]:
    """Fully resolved default options per mode (what a request without options gets)."""
    return {mode: to_dict(resolve_options(None, mode=mode).options) for mode in MODES}

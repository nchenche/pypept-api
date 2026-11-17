"""Embedding options for the API: schema payload for the frontend and request validation.

See docs/dev/work/embedding-refactor/plan.md (§3, §8).
"""

from __future__ import annotations

import hashlib
import json
from typing import Any, Dict, Optional

from app.lib.embedding import options as opts
from app.lib.embedding.capabilities import get_capabilities
from app.lib.embedding.failures import glossary

# Mode actually run by each job endpoint. The template endpoint runs the global restrained
# mode; local rebuild is opt-in until it becomes the default (plan PR 13), see
# ``template_job_mode``.
ENDPOINT_MODES = {
    "generate_conformer": "no_template",
    "generate_3d_from_template": "global_restrained",
}


def template_job_mode(resolved: opts.ResolvedOptions) -> str:
    """Mode a template job runs: ``local_rebuild`` only when the client sent
    ``template.template_mode = "local_rebuild"`` explicitly (opt-in, PR 8)."""
    tpl = resolved.options.template
    if tpl.template_mode == "local_rebuild" and resolved.sources.get("template.template_mode") == "user":
        return "local_rebuild"
    return ENDPOINT_MODES["generate_3d_from_template"]


def local_rebuild_fallback_requested(resolved: opts.ResolvedOptions) -> bool:
    """A failed global restrained job falls back to local rebuild only when the client sent
    ``template.fallback_to_local_rebuild = true`` explicitly (decision Q21, like Q19)."""
    return bool(resolved.options.template.fallback_to_local_rebuild) and (
        resolved.sources.get("template.fallback_to_local_rebuild") == "user"
    )


def schema_payload() -> Dict[str, Any]:
    """Everything the frontend needs to build the options form and explain failure causes."""
    caps = get_capabilities()
    return {
        "schema_version": opts.SCHEMA_VERSION,
        "json_schema": opts.json_schema(),
        "defaults": opts.mode_defaults(),
        "presets": opts.PRESETS,
        "endpoint_modes": dict(ENDPOINT_MODES),
        "failure_causes": glossary(),
        "rdkit": {
            "version": caps.version,
            "has_timeout": caps.has_timeout,
            "has_exceeded_timeout_cause": caps.has_exceeded_timeout_cause,
        },
    }


def schema_etag(payload: Dict[str, Any]) -> str:
    blob = json.dumps(payload, sort_keys=True, default=str)
    return hashlib.sha256(blob.encode()).hexdigest()[:20]


def resolve_request(
    *,
    mode: str,
    embedding_options: Optional[Dict[str, Any]] = None,
    embed_params: Optional[Dict[str, Any]] = None,
    mapping_ratios: Any = None,
    num_confs: Any = None,
) -> opts.ResolvedOptions:
    """Resolve the options of a request; raises ``OptionsValidationError`` (with paths) when invalid."""
    if embedding_options is not None and not isinstance(embedding_options, dict):
        raise opts.OptionsValidationError([{"path": "embedding_options", "message": "must be an object"}])
    if embed_params is not None and not isinstance(embed_params, dict):
        raise opts.OptionsValidationError([{"path": "embed_params", "message": "must be an object"}])
    if mapping_ratios is not None and not isinstance(mapping_ratios, (list, tuple)):
        raise opts.OptionsValidationError([{"path": "mapping_ratios", "message": "must be a list of [ratio, attempts] pairs"}])
    return opts.resolve_options(
        embedding_options,
        mode=mode,
        embed_params=embed_params,
        mapping_ratios=mapping_ratios,
        num_confs=num_confs,
    )

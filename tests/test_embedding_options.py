"""Options model, legacy adapter and parameter factory (plan §3, PR 3).

The equivalence tests compare the factory with a frozen copy of the former
``set_parameters`` / ``update_parameters`` logic, so the no-template behaviour is
provably unchanged.
"""

from __future__ import annotations

import os
import re
from dataclasses import fields
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdDistGeom
from rdkit.Geometry import Point3D

from app.lib.embedding import options as opts
from app.lib.embedding.options import (
    LEGACY_ATTEMPT_SCHEDULE,
    MODES,
    OptionsValidationError,
    auto_timeout_s,
    effective_timeout_s,
    from_dict,
    json_schema,
    mode_defaults,
    resolve_options,
    to_dict,
)
from app.lib.embedding.params import build_embed_params, etkdgv3_defaults

REPO = Path(__file__).resolve().parents[1]
JOB_DEFAULT_EMBED_PARAMS = {"use_random_coords": True, "timeout": 50}
PEPTIDE = "N[C@@H](C)C(=O)N1CCC[C@H]1C(=O)N[C@@H](Cc1ccccc1)C(=O)N[C@@H](CO)C(=O)O"


# ---------------------------------------------------------------------------
# Frozen copy of the former parameter code (app/lib/conformer.py before PR 3)
# ---------------------------------------------------------------------------

def _former_update_parameters(override_params):
    default_embed_params = {
        "custom_bounds": None, "enforce_chirality": False, "ignore_smoothing_failures": True,
        "method": AllChem.ETKDGv3, "num_threads": 4, "timeout": 50, "track_failures": False,
        "use_basic_knowledge": False, "use_random_coords": True,
    }
    return {**default_embed_params, **(override_params or {})}


def _former_set_parameters(**kwargs):
    parameters = kwargs.get("method", AllChem.ETKDGv3())
    parameters.randomSeed = kwargs.get("randomSeed", 0xF00D)
    parameters.useRandomCoords = kwargs.get("useRandomCoords", True)
    parameters.enforceChirality = kwargs.get("enforceChirality", False)
    parameters.verbose = kwargs.get("verbose", False)
    parameters.trackFailures = kwargs.get("trackFailures", False)
    parameters.timeout = kwargs.get("timeout", 10)
    return parameters


def _former_no_template_params(embed_params):
    p = _former_update_parameters(embed_params)
    return _former_set_parameters(
        method=p["method"](), useRandomCoords=p["use_random_coords"], trackFailures=p["track_failures"],
        enforceChirality=p["enforce_chirality"], ignoreSmoothingFailures=p["ignore_smoothing_failures"],
        timeout=p["timeout"], numThreads=p["num_threads"],
    )


def _former_template_params(embed_params):
    p = _former_update_parameters(embed_params)
    return _former_set_parameters(
        method=p["method"](), useRandomCoords=p["use_random_coords"], trackFailures=p["track_failures"],
        enforceChirality=p["enforce_chirality"], ignoreSmoothingFailures=p["ignore_smoothing_failures"],
        useBasicKnowledge=p["use_basic_knowledge"], timeout=p["timeout"], numThreads=p["num_threads"],
        bounds=p["custom_bounds"],
    )


def _attributes(params) -> dict:
    out = {}
    for name in dir(params):
        if name.startswith("_") or name == "trackFailures":
            continue
        value = getattr(params, name)
        if not callable(value):
            out[name] = value
    return out


def _embed(params, *, coord_map=None, num_confs=1):
    mol = Chem.AddHs(Chem.MolFromSmiles(PEPTIDE))
    if coord_map:
        params.SetCoordMap(coord_map)
    params.randomSeed = 1234
    if num_confs > 1:
        assert len(rdDistGeom.EmbedMultipleConfs(mol, num_confs, params)) == num_confs
    else:
        assert rdDistGeom.EmbedMolecule(mol, params) == 0
    return np.array([c.GetPositions() for c in mol.GetConformers()])


def _backbone_coord_map():
    ref = Chem.AddHs(Chem.MolFromSmiles(PEPTIDE))
    assert rdDistGeom.EmbedMolecule(ref, randomSeed=5) == 0
    conf = ref.GetConformer()
    idx = {i for m in ref.GetSubstructMatches(Chem.MolFromSmarts("[NX3][CX4][CX3](=O)")) for i in m}
    centroid = np.mean([list(conf.GetAtomPosition(i)) for i in idx], axis=0)
    return {i: Point3D(*(np.array(list(conf.GetAtomPosition(i))) - centroid)) for i in idx}


# ---------------------------------------------------------------------------
# Equivalence with the former code
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("embed_params", [None, {}, JOB_DEFAULT_EMBED_PARAMS, {"timeout": 20, "enforce_chirality": True}])
def test_no_template_factory_reproduces_former_parameters_except_timeout(embed_params):
    """Only the per-call timeout changed: size-aware unless the client sends one (decision Q16)."""
    n_atoms = 300
    resolved = resolve_options(None, mode="no_template", embed_params=embed_params)
    emb = resolved.options.embedding
    new = build_embed_params(emb, timeout_s=effective_timeout_s(emb, n_atoms))
    former = _former_no_template_params(embed_params)
    new_attrs, former_attrs = _attributes(new), _attributes(former)
    assert {k: v for k, v in new_attrs.items() if k != "timeout"} == {
        k: v for k, v in former_attrs.items() if k != "timeout"}
    sent = (embed_params or {}).get("timeout")
    assert new.timeout == (sent if sent is not None else int(auto_timeout_s(n_atoms)))
    assert new.trackFailures is True
    assert emb.attempt_schedule == LEGACY_ATTEMPT_SCHEDULE and emb.num_conformers == 1


def test_global_restrained_defaults_fail_fast_and_follow_the_template():
    emb = resolve_options(None, mode="global_restrained").options.embedding
    assert (emb.max_iterations, emb.enforce_chirality, emb.force_trans_amides) == (200, False, "auto")
    assert emb.attempt_schedule == [[1.0, 3], [0.8, 3], [0.5, 4]] and emb.time_budget_s == 1500.0
    assert emb.timeout_s is None
    params = build_embed_params(emb, force_trans_amides=False, timeout_s=effective_timeout_s(emb, 580))
    assert (params.maxIterations, params.enforceChirality, params.forceTransAmides, params.timeout) == (200, False, False, 116)
    assert resolve_options(None, mode="global_restrained").options.template.reject_stereo_mismatch is True
    with pytest.raises(ValueError):
        build_embed_params(emb, force_trans_amides=True)   # automatic timeout needs a value


@pytest.mark.parametrize("n_atoms, scale, expected", [
    (10, 1.0, 30.0), (170, 1.0, 34.0), (580, 1.0, 116.0), (2000, 1.0, 300.0), (580, 0.5, 58.0), (2000, 2.0, 600.0),
])
def test_auto_timeout_scales_with_size(n_atoms, scale, expected):
    assert auto_timeout_s(n_atoms, scale) == expected


def test_explicit_timeout_wins_over_automatic():
    emb = resolve_options({"embedding": {"timeout_s": 12}}, mode="global_restrained").options.embedding
    assert effective_timeout_s(emb, 5000) == 12.0
    emb = resolve_options({"embedding": {"timeout_scale": 2}}, mode="no_template").options.embedding
    assert effective_timeout_s(emb, 580) == 232.0


@pytest.mark.parametrize("use_coord_map, num_confs", [(False, 1), (True, 1), (True, 3)])
def test_factory_gives_identical_coordinates(use_coord_map, num_confs):
    cmap = _backbone_coord_map() if use_coord_map else None
    resolved = resolve_options(None, mode="no_template", embed_params=JOB_DEFAULT_EMBED_PARAMS)
    old = _embed(_former_no_template_params(JOB_DEFAULT_EMBED_PARAMS), coord_map=cmap, num_confs=num_confs)
    new = _embed(build_embed_params(resolved.options.embedding), coord_map=cmap, num_confs=num_confs)
    np.testing.assert_array_equal(old, new)


def test_preset_dihedral_parameters_match_plain_etkdgv3():
    former = AllChem.ETKDGv3()
    former.useRandomCoords = True
    former.randomSeed = 99
    assert _attributes(build_embed_params(etkdgv3_defaults(use_random_coords=True), seed=99)) == _attributes(former)


def test_no_parameter_object_is_built_outside_the_factory():
    pattern = re.compile(r"\b(ETKDGv[23]|srETKDGv3|ETKDG|ETDGv2|ETDG|KDG|EmbedParameters)\s*\(")
    allowed = {"app/lib/embedding/params.py", "app/lib/embedding/capabilities.py"}
    production = [*REPO.glob("app/api/*.py"), *REPO.glob("app/services/*.py"), *REPO.glob("app/tasks/*.py"),
                  *REPO.glob("app/lib/*.py"), *REPO.glob("app/lib/embedding/*.py")]
    offenders = []
    for path in production:
        rel = path.relative_to(REPO).as_posix()
        if rel in allowed or rel == "app/lib/conformer_test.py":
            continue
        for n, line in enumerate(path.read_text().splitlines(), 1):
            if pattern.search(line.split("#", 1)[0]):
                offenders.append(f"{rel}:{n}: {line.strip()}")
    assert offenders == []


# ---------------------------------------------------------------------------
# Legacy adapter (decision Q3: explicitly sent keys are applied)
# ---------------------------------------------------------------------------

def test_declared_but_never_applied_keys_now_apply_when_sent():
    resolved = resolve_options(None, mode="no_template", embed_params={
        "num_threads": 4, "use_basic_knowledge": False, "ignore_smoothing_failures": True,
    })
    params = build_embed_params(resolved.options.embedding, timeout_s=50)
    assert (params.numThreads, params.useBasicKnowledge, params.ignoreSmoothingFailures) == (4, False, True)
    assert resolved.sources["embedding.num_threads"] == "legacy_embed_params"


def test_camel_case_aliases_method_names_and_legacy_payload_keys():
    resolved = resolve_options(
        None, mode="global_restrained",
        embed_params={"useRandomCoords": False, "numThreads": 2, "randomSeed": 7, "maxIterations": 30,
                      "method": "srETKDGv3", "trackFailures": False, "verbose": True},
        mapping_ratios=[(1.0, 2), (0.5, 3)], num_confs=2,
    )
    emb = resolved.options.embedding
    assert (emb.use_random_coords, emb.num_threads, emb.random_seed, emb.max_iterations, emb.method) == (
        False, 2, 7, 30, "srETKDGv3")
    assert emb.attempt_schedule == [[1.0, 2], [0.5, 3]] and emb.num_conformers == 2
    assert {n["key"] for n in resolved.notices} == {"trackFailures", "verbose"}
    assert resolved.options.logging.track_failures is True


def test_legacy_callable_method_is_mapped_to_its_name():
    resolved = resolve_options(None, mode="no_template", embed_params={"method": rdDistGeom.ETKDGv2})
    assert resolved.options.embedding.method == "ETKDGv2"


@pytest.mark.parametrize("embed_params, path", [
    ({"custom_bounds": [[0]]}, "embed_params.custom_bounds"),
    ({"bogus": 1}, "embed_params.bogus"),
    ({"method": "ETDG"}, "embedding.method"),
    ({"timeout": -1}, "embedding.timeout_s"),
    ({"num_threads": "four"}, "embedding.num_threads"),
])
def test_invalid_legacy_values_are_reported_with_paths(embed_params, path):
    with pytest.raises(OptionsValidationError) as exc:
        resolve_options(None, mode="no_template", embed_params=embed_params)
    assert path in [e["path"] for e in exc.value.errors]


# ---------------------------------------------------------------------------
# Explicit options, presets, validation
# ---------------------------------------------------------------------------

def test_explicit_options_override_legacy_and_record_sources():
    resolved = resolve_options(
        {"embedding": {"timeout_s": 12, "method": "KDG"}, "template": {"flank_size": 3}},
        mode="no_template", embed_params={"timeout": 50},
    )
    assert resolved.options.embedding.timeout_s == 12.0
    assert resolved.options.embedding.method == "KDG"
    assert resolved.sources["embedding.timeout_s"] == "user"
    assert resolved.sources["template.flank_size"] == "user"
    assert resolved.sources["embedding.box_size_mult"] == "default"


@pytest.mark.parametrize("raw, path", [
    ({"embedding": {"unknown": 1}}, "embedding.unknown"),
    ({"nope": {}}, "nope"),
    ({"template": {"flank_size": 9}}, "template.flank_size"),
    ({"template": {"anchor_atom_set": "all"}}, "template.anchor_atom_set"),
    ({"template": {"severe_clash_factor": 0.8}}, "template.severe_clash_factor"),
    ({"embedding": {"attempt_schedule": [[1.5, 3]]}}, "embedding.attempt_schedule[0][0]"),
    ({"embedding": {"attempt_schedule": [[0.5, 0]]}}, "embedding.attempt_schedule[0][1]"),
    ({"embedding": {"use_random_coords": "yes"}}, "embedding.use_random_coords"),
    ({"embedding": {"time_budget_s": 5000}}, "embedding.time_budget_s"),
    ({"preset": "turbo"}, "preset"),
    ({"schema_version": 2}, "schema_version"),
    ({"logging": 3}, "logging"),
])
def test_invalid_options_are_reported_with_paths(raw, path):
    with pytest.raises(OptionsValidationError) as exc:
        resolve_options(raw, mode="local_rebuild")
    assert path in [e["path"] for e in exc.value.errors]


@pytest.mark.parametrize("mode", MODES)
def test_presets_only_change_their_own_fields(mode):
    default = to_dict(resolve_options(None, mode=mode).options)
    for name in ("fast", "thorough"):
        resolved = resolve_options({"preset": name}, mode=mode)
        changed = {
            f"{section}.{key}"
            for section, values in to_dict(resolved.options).items() if isinstance(values, dict)
            for key, value in values.items() if default[section][key] != value
        }
        preset = opts.PRESETS[name]
        expected = {f"{s}.{k}" for s, v in preset.items() if s != "embedding_by_mode" for k in v}
        expected |= {f"embedding.{k}" for k in preset.get("embedding_by_mode", {}).get(mode, {})}
        assert changed == expected
        assert {p for p, src in resolved.sources.items() if src == "preset"} == expected
    assert to_dict(resolve_options({"preset": "custom"}, mode=mode).options)["template"] == default["template"]


def test_preset_does_not_change_no_template_embedding():
    base = resolve_options(None, mode="no_template").options.embedding
    for name in ("fast", "thorough"):
        assert resolve_options({"preset": name}, mode="no_template").options.embedding == base


def test_local_rebuild_uses_half_of_the_cpu_cores():
    assert resolve_options(None, mode="local_rebuild").options.embedding.num_threads == max(1, (os.cpu_count() or 2) // 2)


def test_force_trans_amides_auto_needs_template_information():
    emb = resolve_options(None, mode="local_rebuild").options.embedding
    assert emb.force_trans_amides == "auto"
    with pytest.raises(ValueError):
        build_embed_params(emb, timeout_s=30)
    with pytest.raises(ValueError):
        build_embed_params(resolve_options(None, mode="global_restrained").options.embedding, timeout_s=30)
    assert build_embed_params(emb, force_trans_amides=False, timeout_s=30).forceTransAmides is False


def test_factory_creates_independent_objects_and_converts_timeout():
    emb = resolve_options({"embedding": {"timeout_s": 12.2}}, mode="no_template").options.embedding
    cmap = {0: Point3D(0, 0, 0)}
    a = build_embed_params(emb, seed=1, coord_map=cmap)
    b = build_embed_params(emb, seed=2)
    assert a is not b and (a.randomSeed, b.randomSeed) == (1, 2)
    assert a.timeout == 13
    assert build_embed_params(emb).randomSeed == opts.LEGACY_DEFAULT_SEED


def test_fingerprint_ignores_seed_and_key_order_but_not_mode_or_values():
    a = resolve_options({"embedding": {"timeout_s": 20, "random_seed": 1}}, mode="no_template")
    b = resolve_options({"embedding": {"random_seed": 2, "timeout_s": 20}}, mode="no_template")
    c = resolve_options({"embedding": {"timeout_s": 21}}, mode="no_template")
    d = resolve_options({"embedding": {"timeout_s": 20}}, mode="global_restrained")
    assert a.fingerprint == b.fingerprint
    assert len({a.fingerprint, c.fingerprint, d.fingerprint}) == 3


# ---------------------------------------------------------------------------
# JSON schema
# ---------------------------------------------------------------------------

def test_json_schema_describes_every_option():
    schema = json_schema()
    assert schema["properties"]["schema_version"]["const"] == opts.SCHEMA_VERSION
    for section, cls in opts.SECTIONS.items():
        props = schema["properties"][section]["properties"]
        assert schema["properties"][section]["additionalProperties"] is False
        assert set(props) == {f.name for f in fields(cls)}
        for name, prop in props.items():
            assert "type" in prop and "default" in prop and "x-advanced" in prop and "x-modes" in prop
    flank = schema["properties"]["template"]["properties"]["flank_size"]
    assert (flank["minimum"], flank["maximum"], flank["default"]) == (0, 6, 2)
    assert schema["properties"]["embedding"]["properties"]["timeout_s"]["x-requires-rdkit"] == "2024.09"


def test_schema_defaults_and_mode_defaults_are_valid_options():
    schema = json_schema()
    defaults = {
        section: {k: v["default"] for k, v in schema["properties"][section]["properties"].items()}
        for section in opts.SECTIONS
    }
    assert to_dict(from_dict(defaults)) == to_dict(opts.ConformerOptions())
    all_defaults = mode_defaults()
    assert set(all_defaults) == set(MODES)
    for options in all_defaults.values():
        from_dict(options)
        assert all(v is not None for k, v in options["embedding"].items()
                   if k not in opts.OPTIONAL_EMBEDDING_FIELDS)

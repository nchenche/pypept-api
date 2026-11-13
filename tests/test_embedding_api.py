"""Embedding options and log endpoints (plan §8, PR 5)."""

from __future__ import annotations

import json

import pytest

from app.lib.embedding.failures import EmbedCallRecord, EmbedLog
from app.services import conformer_jobs_service as svc

SCHEMA_URL = "/api/core/molecules/embedding_options/schema"
VALIDATE_URL = "/api/core/molecules/embedding_options/validate"


def _record(**kw):
    base = dict(mode="no_template", stage="embedding", num_atoms=10, conformers_requested=1,
                conformers_obtained=0, elapsed_s=0.5, outcome="failed", failure_counts={"INITIAL_COORDS": 2})
    return EmbedCallRecord(**{**base, **kw})


# ---------------------------------------------------------------------------
# Schema and validation
# ---------------------------------------------------------------------------

def test_schema_endpoint_returns_schema_defaults_presets_and_glossary(client):
    res = client.get(SCHEMA_URL)
    assert res.status_code == 200
    data = res.get_json()["data"]
    assert data["schema_version"] == 1
    assert set(data["json_schema"]["properties"]) >= {"embedding", "template", "minimization", "logging"}
    assert set(data["defaults"]) == {"no_template", "global_restrained", "local_rebuild"}
    assert data["defaults"]["no_template"]["embedding"]["timeout_s"] is None   # automatic (Q16)
    assert data["defaults"]["global_restrained"]["embedding"]["force_trans_amides"] == "auto"
    assert set(data["presets"]) == {"fast", "default", "thorough", "custom"}
    assert data["endpoint_modes"]["generate_conformer"] == "no_template"
    codes = {c["code"] for c in data["failure_causes"]}
    assert {"INITIAL_COORDS", "BOUNDS_INCONSISTENT"} <= codes
    assert data["rdkit"]["version"]
    assert res.headers["ETag"] and "max-age" in res.headers["Cache-Control"]

    cached = client.get(SCHEMA_URL, headers={"If-None-Match": res.headers["ETag"]})
    assert cached.status_code == 304


def test_validate_resolves_legacy_and_explicit_options(client):
    res = client.post(VALIDATE_URL, json={
        "endpoint": "generate_conformer",
        "embed_params": {"use_random_coords": True, "timeout": 50},
        "embedding_options": {"embedding": {"max_iterations": 30}},
    })
    assert res.status_code == 200
    data = res.get_json()["data"]
    assert data["mode"] == "no_template" and data["fingerprint"]
    assert data["options"]["embedding"]["timeout_s"] == 50.0
    assert data["sources"]["embedding.timeout_s"] == "legacy_embed_params"
    assert data["sources"]["embedding.max_iterations"] == "user"

    res = client.post(VALIDATE_URL, json={"mode": "local_rebuild", "embedding_options": {"preset": "fast"}})
    assert res.get_json()["data"]["options"]["template"]["flank_size"] == 1


@pytest.mark.parametrize("body, status, path", [
    ({"mode": "no_template", "embedding_options": {"template": {"flank_size": 99}}}, 400, "template.flank_size"),
    ({"mode": "no_template", "embed_params": {"custom_bounds": [[1]]}}, 400, "embed_params.custom_bounds"),
    ({"mode": "no_template", "mapping_ratios": 3}, 400, "mapping_ratios"),
    ({"mode": "no_template", "embedding_options": "fast"}, 400, "embedding_options"),
    ({"embedding_options": {}}, 400, None),
    ({"mode": "nope"}, 400, None),
])
def test_validate_rejects_invalid_requests(client, body, status, path):
    res = client.post(VALIDATE_URL, json=body)
    assert res.status_code == status
    payload = res.get_json()
    assert payload["status"] == "error"
    if path:
        assert path in [e["path"] for e in payload["data"]["errors"]]


# ---------------------------------------------------------------------------
# Job creation
# ---------------------------------------------------------------------------

@pytest.fixture()
def captured_tasks(monkeypatch):
    from app.tasks import conformer_tasks

    captured = []

    class _AsyncRes:
        def __init__(self, task_id):
            self.id = task_id

    def _fake_apply_async(*, args=None, task_id=None, **kwargs):
        captured.append(args[1])
        return _AsyncRes(task_id)

    monkeypatch.setattr(conformer_tasks.generate_conformer_task, "apply_async", _fake_apply_async)
    monkeypatch.setattr(conformer_tasks.generate_conformer_from_template_task, "apply_async", _fake_apply_async)
    return captured


@pytest.mark.parametrize("url, extra", [
    ("/api/core/molecules/generate_conformer", {}),
    ("/api/core/molecules/generate_3d_from_template", {"template_id": "tpl"}),
])
def test_job_creation_rejects_invalid_options_before_creating_anything(client, fake_db, captured_tasks, url, extra):
    res = client.post(url, json={"biln": "A-A", "embedding_options": {"embedding": {"method": "XYZ"}}, **extra})
    assert res.status_code == 400
    assert "embedding.method" in [e["path"] for e in res.get_json()["data"]["errors"]]
    assert fake_db[svc.CONFORMER_JOBS_COLLECTION].docs == {} and captured_tasks == []


@pytest.mark.parametrize("url, extra", [
    ("/api/core/molecules/generate_conformer", {}),
    ("/api/core/molecules/generate_3d_from_template", {"template_id": "tpl"}),
])
def test_job_creation_forwards_options_without_injected_defaults(client, fake_db, captured_tasks, url, extra):
    options = {"preset": "fast", "embedding": {"timeout_s": 120}}
    res = client.post(url, json={"biln": "A-A", "embedding_options": options, **extra})
    assert res.status_code == 202
    payload = captured_tasks[0]
    assert payload["embedding_options"] == options
    assert payload["embed_params"] is None

    client.post(url, json={"biln": "A-A", "embed_params": {"timeout": 20}, **extra})
    assert captured_tasks[1]["embed_params"] == {"timeout": 20}


# ---------------------------------------------------------------------------
# Embedding log endpoint
# ---------------------------------------------------------------------------

def _job_with_log(job_id="job-log", session_id="sess-1", entries=2):
    svc.create_job(job_id=job_id, session_id=session_id, inputs={})
    log = EmbedLog(job_id=job_id, sink=svc.MongoEmbedLogSink(job_id=job_id, min_interval_s=0))
    log.start(mode="no_template", options={"embedding": {"timeout_s": 50.0}}, fingerprint="fp")
    for _ in range(entries):
        log.record_call(_record())
    log.finish("failed")


def _log_url(job_id="job-log", **params):
    query = "&".join(f"{k}={v}" for k, v in params.items())
    return f"/api/core/molecules/conformer_jobs/{job_id}/embed_log" + (f"?{query}" if query else "")


def test_embed_log_endpoint_returns_entries_and_supports_since_seq(client, fake_db):
    _job_with_log()
    res = client.get(_log_url(session_id="sess-1"))
    assert res.status_code == 200
    data = res.get_json()["data"]
    assert data["mode"] == "no_template" and data["outcome"] == "failed"
    assert [e["seq"] for e in data["entries"]] == [1, 2]
    assert data["summary"]["failure_totals"] == {"INITIAL_COORDS": 4}
    assert data["job_state"] == "queued"

    res = client.get(_log_url(session_id="sess-1", since_seq=1))
    assert [e["seq"] for e in res.get_json()["data"]["entries"]] == [2]


def test_embed_log_endpoint_download(client, fake_db):
    _job_with_log()
    res = client.get(_log_url(session_id="sess-1", download=1))
    assert res.status_code == 200
    assert res.headers["Content-Disposition"] == 'attachment; filename="pepedit-embed-log-job-log.json"'
    assert res.mimetype == "application/json"
    assert len(json.loads(res.data)["entries"]) == 2


def test_embed_log_endpoint_access_and_errors(client, fake_db):
    _job_with_log()
    assert client.get(_log_url(session_id="other")).status_code == 404
    assert client.get(_log_url()).status_code == 404
    assert client.get(_log_url("missing", session_id="sess-1")).status_code == 404
    assert client.get(_log_url(session_id="sess-1", since_seq="x")).status_code == 400
    assert client.get(_log_url(session_id="sess-1", since_seq=-1)).status_code == 400

    svc.create_job(job_id="queued", inputs={})
    res = client.get(_log_url("queued"))
    assert res.status_code == 200
    assert res.get_json()["data"]["entries"] == [] and res.get_json()["data"]["outcome"] is None


# ---------------------------------------------------------------------------
# Options actually used, stored by the task
# ---------------------------------------------------------------------------

def test_task_stores_the_options_actually_used(app, monkeypatch, fake_db):
    from app.services import pypept_service
    from app.tasks import conformer_tasks

    def fake_service(**kwargs):
        assert kwargs["mapping_ratios"] == [[1.0, 2]] and kwargs["num_confs"] == 2
        log = kwargs["embed_log"]
        log.start(mode="no_template", options={"embedding": {"timeout_s": 50.0}}, fingerprint="fp1",
                  sources={"embedding.timeout_s": "default"})
        return True, object()

    monkeypatch.setattr(pypept_service, "generate_conformer", fake_service)
    monkeypatch.setattr(pypept_service, "get_molecular_properties", lambda mol: {"PDB": "x"})
    monkeypatch.setattr(conformer_tasks, "_record_conformer_completed", lambda *a, **k: None)
    svc.create_job(job_id="job-o", inputs={})
    with app.app_context():
        conformer_tasks.generate_conformer_task.apply(
            args=["job-o", {"biln": "A-A", "mapping_ratios": [[1.0, 2]], "num_confs": 2}])

    job = svc.serialize_job(svc.get_job(job_id="job-o"))
    assert job["embedding_options"] == {
        "mode": "no_template", "options": {"embedding": {"timeout_s": 50.0}}, "fingerprint": "fp1",
        "sources": {"embedding.timeout_s": "default"},
    }
    assert job["embed_log_summary"]["outcome"] == "success"

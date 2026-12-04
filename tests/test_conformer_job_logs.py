"""Embedding-log persistence and Celery task wiring (plan §7.2, PR 4)."""

from __future__ import annotations

from datetime import datetime, timezone

import pytest
from celery.exceptions import SoftTimeLimitExceeded

from app.lib.embedding.failures import EmbedCallRecord, EmbedLog
from app.services import conformer_jobs_service as svc


@pytest.fixture()
def db(fake_db):
    return fake_db


def _record(seq_hint=0, **kw):
    base = dict(mode="no_template", stage="embedding", num_atoms=10, conformers_requested=1,
                conformers_obtained=1, elapsed_s=0.5, outcome="success", seed=seq_hint)
    return EmbedCallRecord(**{**base, **kw})


def test_sink_persists_header_entries_and_summary(db):
    sink = svc.MongoEmbedLogSink(job_id="job-1", min_interval_s=3600)
    log = EmbedLog(job_id="job-1", sink=sink)
    log.start(mode="no_template", options={"embedding": {}}, fingerprint="fp")
    log.record_call(_record(1, outcome="failed", conformers_obtained=0, failure_counts={"INITIAL_COORDS": 4}))
    log.record_call(_record(2))

    doc = db[svc.CONFORMER_JOB_LOGS_COLLECTION].docs["job-1"]
    assert doc["header"]["mode"] == "no_template" and doc["expires_at"] > datetime.now(timezone.utc)
    assert len(doc["entries"]) == 1   # the first append flushes, the next one is buffered (throttle)

    summary = log.finish("success")
    doc = db[svc.CONFORMER_JOB_LOGS_COLLECTION].docs["job-1"]
    assert [e["seq"] for e in doc["entries"]] == [1, 2]
    assert doc["outcome"] == "success" and doc["summary"] == summary and doc["total_entries"] == 2

    page = svc.get_job_log(job_id="job-1", since_seq=1)
    assert [e["seq"] for e in page["entries"]] == [2]
    out = svc.serialize_job_log(page)
    assert out["job_id"] == "job-1" and out["mode"] == "no_template" and out["summary"]["embed_calls"] == 2
    assert svc.get_job_log(job_id="missing") is None


def test_update_job_stores_summary_and_delete_removes_logs(db):
    svc.create_job(job_id="job-2", inputs={})
    svc.update_job(job_id="job-2", embed_log_summary={"outcome": "failed", "embed_calls": 3})
    assert svc.serialize_job(svc.get_job(job_id="job-2"))["embed_log_summary"]["embed_calls"] == 3

    svc.init_job_log(job_id="job-2", header={"mode": "no_template"})
    result = svc.delete_jobs(job_ids=["job-2"])
    assert result["deleted"] == ["job-2"]
    assert "job-2" not in db[svc.CONFORMER_JOB_LOGS_COLLECTION].docs


# ---------------------------------------------------------------------------
# Celery tasks
# ---------------------------------------------------------------------------

def _run_task(app, monkeypatch, db, fake_service, *, template=False):
    from app.services import pypept_service
    from app.tasks import conformer_tasks

    name = "generate_conformer_from_template" if template else "generate_conformer"
    monkeypatch.setattr(pypept_service, name, fake_service)
    monkeypatch.setattr(pypept_service, "get_molecular_properties", lambda mol: {"PDB": "x"})
    monkeypatch.setattr(conformer_tasks, "_record_conformer_completed", lambda *a, **k: None)
    svc.create_job(job_id="job-t", inputs={})
    task = conformer_tasks.generate_conformer_from_template_task if template else conformer_tasks.generate_conformer_task
    with app.app_context():
        task.apply(args=["job-t", {"biln": "A-A", "embedding_options": {"preset": "fast"}}])
    return db[svc.CONFORMER_JOBS_COLLECTION].docs["job-t"], db[svc.CONFORMER_JOB_LOGS_COLLECTION].docs.get("job-t")


def _service_writing_log(result, *, raises=None, expect_options=True):
    def fake(**kwargs):
        log = kwargs["embed_log"]
        if expect_options:
            assert kwargs["embedding_options"] == {"preset": "fast"}
        log.start(mode="no_template")
        log.record_call(_record(1, outcome="failed", conformers_obtained=0, failure_counts={"EXCEEDED_TIMEOUT": 1}))
        if raises is not None:
            raise raises
        return result
    return fake


@pytest.mark.parametrize("template", [False, True])
def test_task_success_stores_summary_and_log(app, monkeypatch, db, template):
    job, log = _run_task(app, monkeypatch, db, _service_writing_log((True, object())), template=template)
    assert job["state"] == "success"
    assert job["embed_log_summary"]["outcome"] == "success"
    assert job["embed_log_summary"]["failure_totals"] == {"EXCEEDED_TIMEOUT": 1}
    assert log["outcome"] == "success" and len(log["entries"]) == 1


@pytest.mark.parametrize("template", [False, True])
def test_task_failure_stores_failed_summary(app, monkeypatch, db, template):
    job, log = _run_task(app, monkeypatch, db, _service_writing_log((False, None)), template=template)
    assert job["state"] == "failed" and job["embed_log_summary"]["outcome"] == "failed"
    assert log["outcome"] == "failed"


@pytest.mark.parametrize("exc, outcome", [(RuntimeError("boom"), "error"), (SoftTimeLimitExceeded(), "timeout")])
def test_task_exception_flushes_the_log(app, monkeypatch, db, exc, outcome):
    job, log = _run_task(app, monkeypatch, db, _service_writing_log(None, raises=exc))
    assert job["state"] == "failed" and job["embed_log_summary"]["outcome"] == outcome
    assert log["outcome"] == outcome and len(log["entries"]) == 1


def test_no_template_task_exposes_ss_quality(app, monkeypatch, db):
    quality = {"method": "ideal_segments", "helix_hbonds": {"n": 6, "ok": 6, "fraction_ok": 1.0, "mean": 3.05}}

    def fake(**kwargs):
        kwargs["embed_log"].start(mode="no_template")
        kwargs["report"]["ss_quality"] = quality
        return True, object()

    job, _ = _run_task(app, monkeypatch, db, fake)
    assert job["state"] == "success"
    assert job["result_ref"]["ss_quality"] == quality


def test_no_template_task_exposes_warnings(app, monkeypatch, db):
    warning = {"code": "protonation_failed", "ph_value": 7.4, "message": "failed"}

    def fake(**kwargs):
        kwargs["embed_log"].start(mode="no_template")
        kwargs["report"]["warnings"] = [warning]
        return True, object()

    job, _ = _run_task(app, monkeypatch, db, fake)
    assert job["state"] == "success"
    assert job["result_ref"]["warnings"] == [warning]

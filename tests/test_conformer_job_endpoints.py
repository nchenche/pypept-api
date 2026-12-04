import pytest

from app.services import conformer_jobs_service as svc
from app.services import owners_service


class _FakeCursor:
    def __init__(self, docs):
        self._docs = list(docs)

    def sort(self, key, direction):
        reverse = direction == -1
        self._docs.sort(key=lambda d: d.get(key), reverse=reverse)
        return self

    def limit(self, n):
        self._docs = self._docs[:n]
        return self

    def __iter__(self):
        return iter(self._docs)


class _FakeCollection:
    def __init__(self):
        self.docs = {}

    def create_index(self, *args, **kwargs):
        return None

    def insert_one(self, doc):
        self.docs[doc["_id"]] = dict(doc)

    def find_one(self, query):
        return self.docs.get(query.get("_id"))

    def find_one_and_update(self, query, update, return_document=None):
        doc = self.docs.get(query.get("_id"))
        if not doc:
            return None
        doc.update(update.get("$set", {}))
        return doc

    def update_one(self, query, update, upsert=False):
        doc = self.docs.get(query.get("_id"))
        if not doc:
            if upsert:
                # Simulate upsert
                new_doc = {"_id": query.get("_id")}
                new_doc.update(update.get("$setOnInsert", {}))
                new_doc.update(update.get("$set", {}))
                self.docs[query.get("_id")] = new_doc
            return
        doc.update(update.get("$set", {}))

    def find(self, query, projection=None):
        def _match(d):
            for k, v in query.items():
                if k == "created_at" and isinstance(v, dict) and "$lt" in v:
                    if not (d.get("created_at") < v["$lt"]):
                        return False
                else:
                    if d.get(k) != v:
                        return False
            return True

        return _FakeCursor([d for d in self.docs.values() if _match(d)])


class _FakeDB:
    def __init__(self, coll, owner_coll=None):
        self._coll = coll
        self._owner_coll = owner_coll or _FakeCollection()
        self._logs = _FakeCollection()

    def __getitem__(self, name):
        if name == svc.CONFORMER_JOBS_COLLECTION:
            return self._coll
        if name == svc.CONFORMER_JOB_LOGS_COLLECTION:
            return self._logs
        if name == owners_service.OWNER_IDS_COLLECTION:
            return self._owner_coll
        return self._coll


class _FakeMol:
    def GetPropsAsDict(self):
        return {"SMILES": "C"}

    def GetProp(self, name):
        return "C"


def _patch_db(monkeypatch, coll, owner_coll=None):
    """Helper to patch DB for both conformer_jobs_service and owners_service."""
    fake_db = _FakeDB(coll, owner_coll)
    monkeypatch.setattr(svc, "get_db", lambda name=None, **kwargs: fake_db)
    monkeypatch.setattr(owners_service, "get_db", lambda name=None, **kwargs: fake_db)


def test_generate_conformer_enqueues_and_returns_job(client, monkeypatch):
    coll = _FakeCollection()
    owner_coll = _FakeCollection()
    _patch_db(monkeypatch, coll, owner_coll)

    # Avoid heavy RDKit work: patch the service call used by the task.
    from app.services import pypept_service

    monkeypatch.setattr(pypept_service, "generate_conformer", lambda **kwargs: (True, _FakeMol()))

    res = client.post(
        "/api/core/molecules/generate_conformer",
        json={"biln": "A-A", "ss_constraints": ["--"], "db_name": "pepedit"},
    )
    assert res.status_code == 202
    body = res.get_json()
    job_id = body["data"]["job_id"]
    session_id = body["data"]["session_id"]

    # Job doc created with session_id
    assert job_id in coll.docs
    assert coll.docs[job_id].get("session_id") == session_id

    # Status endpoint returns the job when session_id provided
    res2 = client.get(f"/api/core/molecules/conformer_jobs/{job_id}?db_name=pepedit&session_id={session_id}")
    assert res2.status_code == 200
    doc = res2.get_json()["data"]
    assert doc["job_id"] == job_id


def test_generate_conformer_defaults_owner_id_to_session_id(client, monkeypatch):
    coll = _FakeCollection()
    owner_coll = _FakeCollection()
    _patch_db(monkeypatch, coll, owner_coll)

    captured = {}

    from app.tasks import conformer_tasks

    class _AsyncRes:
        def __init__(self, task_id: str):
            self.id = task_id

    def _fake_apply_async(*, args=None, task_id=None, **kwargs):
        # args == [job_id, task_payload]
        captured["job_id"] = args[0] if args else None
        captured["payload"] = args[1] if args and len(args) > 1 else None
        return _AsyncRes(task_id or "task-id")

    monkeypatch.setattr(conformer_tasks.generate_conformer_task, "apply_async", _fake_apply_async)

    session_id = "session-owner-1"
    res = client.post(
        "/api/core/molecules/generate_conformer",
        headers={"X-Session-Id": session_id},
        json={"biln": "A-A", "db_name": "pepedit"},
    )
    assert res.status_code == 202
    assert captured.get("payload", {}).get("owner_id") == session_id


def test_generate_conformer_job_access_denied_without_session(client, monkeypatch):
    """Job access is denied if session_id doesn't match."""
    coll = _FakeCollection()
    owner_coll = _FakeCollection()
    _patch_db(monkeypatch, coll, owner_coll)

    from app.services import pypept_service
    monkeypatch.setattr(pypept_service, "generate_conformer", lambda **kwargs: (True, _FakeMol()))

    res = client.post(
        "/api/core/molecules/generate_conformer",
        json={"biln": "A-A", "db_name": "pepedit"},
    )
    assert res.status_code == 202
    body = res.get_json()
    job_id = body["data"]["job_id"]

    # Access without session_id should fail (job has session_id set)
    res2 = client.get(f"/api/core/molecules/conformer_jobs/{job_id}?db_name=pepedit")
    assert res2.status_code == 404

    # Access with wrong session_id should fail
    res3 = client.get(f"/api/core/molecules/conformer_jobs/{job_id}?db_name=pepedit&session_id=wrong-session")
    assert res3.status_code == 404


def test_generate_conformer_from_template_enqueues_and_returns_job(client, monkeypatch):
    coll = _FakeCollection()
    owner_coll = _FakeCollection()
    _patch_db(monkeypatch, coll, owner_coll)

    # Avoid heavy RDKit work: patch the service call used by the task.
    from app.services import pypept_service

    monkeypatch.setattr(
        pypept_service,
        "generate_conformer_from_template",
        lambda **kwargs: (True, "PDB", _FakeMol()),
    )

    res = client.post(
        "/api/core/molecules/generate_3d_from_template",
        json={
            "biln": "A-A",
            "template_id": "tmpl-1",
            "scaffold_mappings": [],
            "db_name": "pepedit",
        },
    )
    assert res.status_code == 202
    body = res.get_json()
    job_id = body["data"]["job_id"]
    session_id = body["data"].get("session_id")

    # Job doc created
    assert job_id in coll.docs

    # Status endpoint returns the job (with session_id if present)
    url = f"/api/core/molecules/conformer_jobs/{job_id}?db_name=pepedit"
    if session_id:
        url += f"&session_id={session_id}"
    res2 = client.get(url)
    assert res2.status_code == 200
    doc = res2.get_json()["data"]
    assert doc["job_id"] == job_id


def test_generate_conformer_from_template_defaults_owner_id_to_session_id(client, monkeypatch):
    coll = _FakeCollection()
    owner_coll = _FakeCollection()
    _patch_db(monkeypatch, coll, owner_coll)

    captured = {}

    from app.tasks import conformer_tasks

    class _AsyncRes:
        def __init__(self, task_id: str):
            self.id = task_id

    def _fake_apply_async(*, args=None, task_id=None, **kwargs):
        captured["job_id"] = args[0] if args else None
        captured["payload"] = args[1] if args and len(args) > 1 else None
        return _AsyncRes(task_id or "task-id")

    monkeypatch.setattr(conformer_tasks.generate_conformer_from_template_task, "apply_async", _fake_apply_async)

    session_id = "session-owner-2"
    res = client.post(
        "/api/core/molecules/generate_3d_from_template",
        headers={"X-Session-Id": session_id},
        json={
            "biln": "A-A",
            "template_id": "tmpl-1",
            "scaffold_mappings": [],
            "db_name": "pepedit",
        },
    )
    assert res.status_code == 202
    assert captured.get("payload", {}).get("owner_id") == session_id


def test_cancel_job_marks_canceled(client, monkeypatch):
    coll = _FakeCollection()
    owner_coll = _FakeCollection()
    _patch_db(monkeypatch, coll, owner_coll)

    # Create a queued job directly (no session_id, so accessible without it)
    svc.create_job(job_id="job-x", db_name="pepedit", owner_id=None, session_id=None, ttl_days=7)

    calls = []

    from app.tasks import celery_app as celery_mod

    def _fake_revoke(task_id, terminate=False, signal=None):
        calls.append((task_id, terminate, signal))

    monkeypatch.setattr(celery_mod.celery_app.control, "revoke", _fake_revoke)

    res = client.post("/api/core/molecules/conformer_jobs/job-x/cancel?db_name=pepedit")
    assert res.status_code == 200
    assert coll.docs["job-x"]["state"] == "canceled"
    assert calls and calls[0][0] == "job-x"


def test_cancel_job_requires_session_when_job_has_session(client, monkeypatch):
    """Cancel should require matching session_id if job has one."""
    coll = _FakeCollection()
    owner_coll = _FakeCollection()
    _patch_db(monkeypatch, coll, owner_coll)

    session_id = "test-session-123"
    svc.create_job(job_id="job-y", db_name="pepedit", owner_id=None, session_id=session_id, ttl_days=7)

    calls = []
    from app.tasks import celery_app as celery_mod
    monkeypatch.setattr(celery_mod.celery_app.control, "revoke", lambda *a, **k: calls.append(a))

    # Without session_id should fail
    res = client.post("/api/core/molecules/conformer_jobs/job-y/cancel?db_name=pepedit")
    assert res.status_code == 404

    # With correct session_id should succeed
    res2 = client.post(f"/api/core/molecules/conformer_jobs/job-y/cancel?db_name=pepedit&session_id={session_id}")
    assert res2.status_code == 200
    assert coll.docs["job-y"]["state"] == "canceled"


def test_list_jobs(client, monkeypatch):
    coll = _FakeCollection()
    owner_coll = _FakeCollection()
    _patch_db(monkeypatch, coll, owner_coll)

    svc.create_job(job_id="job-1", db_name="pepedit", owner_id=None, session_id=None, ttl_days=7)
    svc.create_job(job_id="job-2", db_name="pepedit", owner_id="abc", session_id=None, ttl_days=7)

    res = client.get("/api/core/molecules/conformer_jobs?db_name=pepedit&scope=anonymous")
    assert res.status_code == 200
    items = res.get_json()["data"]["items"]
    assert len(items) == 1
    assert items[0]["scope"] == "anonymous"


def test_list_jobs_by_session(client, monkeypatch):
    """List jobs filtered by session_id."""
    coll = _FakeCollection()
    owner_coll = _FakeCollection()
    _patch_db(monkeypatch, coll, owner_coll)

    session_a = "session-a"
    session_b = "session-b"
    svc.create_job(job_id="job-1", db_name="pepedit", owner_id=None, session_id=session_a, ttl_days=7)
    svc.create_job(job_id="job-2", db_name="pepedit", owner_id=None, session_id=session_a, ttl_days=7)
    svc.create_job(job_id="job-3", db_name="pepedit", owner_id=None, session_id=session_b, ttl_days=7)

    res = client.get(f"/api/core/molecules/conformer_jobs?db_name=pepedit&session_id={session_a}")
    assert res.status_code == 200
    items = res.get_json()["data"]["items"]
    assert len(items) == 2
    assert all(it["session_id"] == session_a for it in items)


@pytest.mark.parametrize(
    "endpoint, task_name, body",
    [
        ("generate_conformer", "generate_conformer_task", {"biln": "A-A"}),
        ("generate_3d_from_template", "generate_conformer_from_template_task",
         {"biln": "A-A", "template_id": "tmpl-1", "scaffold_mappings": []}),
    ],
)
@pytest.mark.parametrize("query, expected", [("", True), ("?is_protonated=false", False)])
def test_conformer_endpoints_protonate_by_default(client, monkeypatch, endpoint, task_name, body, query, expected):
    _patch_db(monkeypatch, _FakeCollection(), _FakeCollection())
    from app.tasks import conformer_tasks

    captured = {}

    class _AsyncRes:
        id = "task-id"

    def _fake_apply_async(*, args=None, task_id=None, **kwargs):
        captured["payload"] = args[1]
        return _AsyncRes()

    monkeypatch.setattr(getattr(conformer_tasks, task_name), "apply_async", _fake_apply_async)
    res = client.post(f"/api/core/molecules/{endpoint}{query}", json={**body, "db_name": "pepedit"})
    assert res.status_code == 202
    assert captured["payload"]["is_protonated"] is expected

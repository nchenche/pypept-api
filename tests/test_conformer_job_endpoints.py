from app.services import conformer_jobs_service as svc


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

    def update_one(self, query, update):
        doc = self.docs.get(query.get("_id"))
        if not doc:
            return
        doc.update(update.get("$set", {}))

    def find(self, query):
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
    def __init__(self, coll):
        self._coll = coll

    def __getitem__(self, name):
        assert name == svc.CONFORMER_JOBS_COLLECTION
        return self._coll


class _FakeMol:
    def GetPropsAsDict(self):
        return {"SMILES": "C"}


def test_generate_conformer_enqueues_and_returns_job(client, monkeypatch):
    coll = _FakeCollection()
    monkeypatch.setattr(svc, "get_db", lambda name=None, **kwargs: _FakeDB(coll))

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

    # Job doc created
    assert job_id in coll.docs

    # Status endpoint returns the job
    res2 = client.get(f"/api/core/molecules/conformer_jobs/{job_id}?db_name=pepedit")
    assert res2.status_code == 200
    doc = res2.get_json()["data"]
    assert doc["job_id"] == job_id


def test_generate_conformer_from_template_enqueues_and_returns_job(client, monkeypatch):
    coll = _FakeCollection()
    monkeypatch.setattr(svc, "get_db", lambda name=None, **kwargs: _FakeDB(coll))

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

    # Job doc created
    assert job_id in coll.docs

    # Status endpoint returns the job
    res2 = client.get(f"/api/core/molecules/conformer_jobs/{job_id}?db_name=pepedit")
    assert res2.status_code == 200
    doc = res2.get_json()["data"]
    assert doc["job_id"] == job_id


def test_cancel_job_marks_canceled(client, monkeypatch):
    coll = _FakeCollection()
    monkeypatch.setattr(svc, "get_db", lambda name=None, **kwargs: _FakeDB(coll))

    # Create a queued job directly
    svc.create_job(job_id="job-x", db_name="pepedit", owner_id=None, ttl_days=7)

    calls = []

    from app.tasks import celery_app as celery_mod

    def _fake_revoke(task_id, terminate=False, signal=None):
        calls.append((task_id, terminate, signal))

    monkeypatch.setattr(celery_mod.celery_app.control, "revoke", _fake_revoke)

    res = client.post("/api/core/molecules/conformer_jobs/job-x/cancel?db_name=pepedit")
    assert res.status_code == 200
    assert coll.docs["job-x"]["state"] == "canceled"
    assert calls and calls[0][0] == "job-x"


def test_list_jobs(client, monkeypatch):
    coll = _FakeCollection()
    monkeypatch.setattr(svc, "get_db", lambda name=None, **kwargs: _FakeDB(coll))

    svc.create_job(job_id="job-1", db_name="pepedit", owner_id=None, ttl_days=7)
    svc.create_job(job_id="job-2", db_name="pepedit", owner_id="abc", ttl_days=7)

    res = client.get("/api/core/molecules/conformer_jobs?db_name=pepedit&scope=anonymous")
    assert res.status_code == 200
    items = res.get_json()["data"]["items"]
    assert len(items) == 1
    assert items[0]["scope"] == "anonymous"

from datetime import datetime, timezone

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
        self.indexes = []

    def create_index(self, *args, **kwargs):
        self.indexes.append((args, kwargs))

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


def test_create_get_update_list_serialize(monkeypatch):
    coll = _FakeCollection()
    monkeypatch.setattr(svc, "get_db", lambda name=None, **kwargs: _FakeDB(coll))

    created = svc.create_job(job_id="job-1", db_name="pepedit", owner_id=None, ttl_days=7)
    assert created["job_id"] == "job-1"
    assert created["scope"] == "anonymous"

    doc = svc.get_job(job_id="job-1", db_name="pepedit")
    assert doc is not None

    svc.update_job(job_id="job-1", db_name="pepedit", state="running")
    doc2 = svc.get_job(job_id="job-1", db_name="pepedit")
    assert doc2["state"] == "running"

    docs = svc.list_jobs(db_name="pepedit", scope="anonymous", limit=10)
    assert len(docs) == 1

    out = svc.serialize_job(doc2)
    assert out["job_id"] == "job-1"
    assert out["state"] == "running"
    assert isinstance(out["created_at"], str)


def test_list_before(monkeypatch):
    coll = _FakeCollection()
    monkeypatch.setattr(svc, "get_db", lambda name=None, **kwargs: _FakeDB(coll))

    svc.create_job(job_id="job-1", db_name="pepedit", owner_id="abc", ttl_days=7)
    svc.create_job(job_id="job-2", db_name="pepedit", owner_id="abc", ttl_days=7)

    # Force created_at ordering
    coll.docs["job-1"]["created_at"] = datetime(2020, 1, 1, tzinfo=timezone.utc)
    coll.docs["job-2"]["created_at"] = datetime(2021, 1, 1, tzinfo=timezone.utc)

    docs = svc.list_jobs(
        db_name="pepedit",
        owner_id="abc",
        limit=10,
        before=datetime(2021, 1, 1, tzinfo=timezone.utc),
    )
    assert [d["job_id"] for d in docs] == ["job-1"]

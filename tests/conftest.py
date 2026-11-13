import os

import pytest

from app import create_app


@pytest.fixture(autouse=True)
def _celery_eager_env(monkeypatch):
    # Ensure Celery runs tasks inline for unit tests.
    monkeypatch.setenv("CELERY_TASK_ALWAYS_EAGER", "1")
    monkeypatch.setenv("CELERY_TASK_EAGER_PROPAGATES", "1")


@pytest.fixture()
def app():
    app = create_app("test")
    app.config.update(TESTING=True)
    return app


@pytest.fixture()
def client(app):
    return app.test_client()


class FakeCollection:
    """Minimal in-memory Mongo collection (operators used by the job and log services)."""

    def __init__(self):
        self.docs = {}

    def create_index(self, *args, **kwargs):
        return None

    def insert_one(self, doc):
        self.docs[doc["_id"]] = dict(doc)

    def find_one(self, query, projection=None):
        return self.docs.get(query.get("_id"))

    def find(self, query, projection=None):
        ids = query.get("_id", {}).get("$in") if isinstance(query.get("_id"), dict) else None
        return [d for k, d in self.docs.items() if ids is None or k in ids]

    def update_one(self, query, update, upsert=False):
        doc = self.docs.get(query["_id"])
        if doc is None:
            if not upsert:
                return
            doc = self.docs[query["_id"]] = {"_id": query["_id"], **update.get("$setOnInsert", {})}
        doc.update(update.get("$set", {}))
        for key, spec in update.get("$push", {}).items():
            doc.setdefault(key, []).extend(spec["$each"])

    def find_one_and_update(self, query, update, return_document=None, **kwargs):
        doc = self.docs.get(query.get("_id"))
        if doc is not None:
            doc.update(update.get("$set", {}))
        return doc

    def delete_many(self, query):
        ids = query["_id"]["$in"]
        for i in ids:
            self.docs.pop(i, None)

        class _Result:
            deleted_count = len(ids)

        return _Result()


class FakeDB:
    def __init__(self):
        self.colls = {}

    def __getitem__(self, name):
        return self.colls.setdefault(name, FakeCollection())


@pytest.fixture()
def fake_db(monkeypatch):
    """Route the conformer-job, job-log and owner services to one in-memory database."""
    from app.services import conformer_jobs_service, owners_service

    db = FakeDB()
    monkeypatch.setattr(conformer_jobs_service, "get_db", lambda name=None, **kwargs: db)
    monkeypatch.setattr(owners_service, "get_db", lambda name=None, **kwargs: db)
    return db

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

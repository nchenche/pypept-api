from __future__ import annotations

import os
from typing import Any

from celery import Celery
from celery.schedules import crontab


celery_app = Celery("pypept_api")


def _env_bool(name: str, default: bool) -> bool:
  raw = os.getenv(name)
  if raw is None:
    return default
  return str(raw).strip().lower() in {"1", "true", "yes", "y", "on"}


def init_celery(flask_app: Any | None = None) -> Celery:
  """Initialize the shared Celery instance.

  This is meant to be called from the Flask app factory.

  Notes:
  - For reliable immediate termination (revoke(terminate=True)), run workers with
    a prefork pool (Celery default). Thread/gevent pools cannot be killed the same way.
  """

  # Ensure Python logging is configured in worker-only contexts too.
  # The Flask app factory calls this already, but `celery -A ... worker` does not.
  try:
    from app.logging_utils import configure_logging

    configure_logging(os.getenv("PYPEPT_LOG_LEVEL"))
  except Exception:
    # Never prevent Celery from starting due to logging wiring.
    pass

  if flask_app is not None:
    conf = flask_app.config
    redis_url = conf.get("REDIS_URL")
    broker_url = conf.get("CELERY_BROKER_URL")
    result_backend = conf.get("CELERY_RESULT_BACKEND")
    always_eager = bool(conf.get("CELERY_TASK_ALWAYS_EAGER", False))
    eager_propagates = bool(conf.get("CELERY_TASK_EAGER_PROPAGATES", False))
    track_started = bool(conf.get("CELERY_TASK_TRACK_STARTED", True))
    acks_late = bool(conf.get("CELERY_TASK_ACKS_LATE", True))
    prefetch = int(conf.get("CELERY_WORKER_PREFETCH_MULTIPLIER", 1))
    soft_limit = int(conf.get("CELERY_TASK_SOFT_TIME_LIMIT", 1800))
    hard_limit = int(conf.get("CELERY_TASK_TIME_LIMIT", 2100))
    result_expires = int(conf.get("CELERY_RESULT_EXPIRES", 7 * 86400))
  else:
    redis_url = os.getenv("REDIS_URL", "redis://localhost:6379/0")
    broker_url = os.getenv("CELERY_BROKER_URL", redis_url)
    result_backend = os.getenv("CELERY_RESULT_BACKEND", redis_url)
    always_eager = _env_bool("CELERY_TASK_ALWAYS_EAGER", False)
    eager_propagates = _env_bool("CELERY_TASK_EAGER_PROPAGATES", False)
    track_started = _env_bool("CELERY_TASK_TRACK_STARTED", True)
    acks_late = _env_bool("CELERY_TASK_ACKS_LATE", True)
    prefetch = int(os.getenv("CELERY_WORKER_PREFETCH_MULTIPLIER", "1"))
    soft_limit = int(os.getenv("CELERY_TASK_SOFT_TIME_LIMIT", "1800"))
    hard_limit = int(os.getenv("CELERY_TASK_TIME_LIMIT", "2100"))
    result_expires = int(os.getenv("CELERY_RESULT_EXPIRES", str(7 * 86400)))

  celery_app.conf.update(
    broker_url=broker_url,
    result_backend=result_backend,
    result_expires=result_expires,
    task_track_started=track_started,
    task_acks_late=acks_late,
    worker_prefetch_multiplier=prefetch,
    task_soft_time_limit=soft_limit,
    task_time_limit=hard_limit,
    broker_connection_retry_on_startup=True,
    task_always_eager=always_eager,
    task_eager_propagates=eager_propagates,
    task_serializer="json",
    accept_content=["json"],
    result_serializer="json",
    timezone="UTC",
    enable_utc=True,
    # Ensure the worker imports modules that define @celery_app.task functions.
    # This is the most reliable way to avoid "Received unregistered task".
    imports=(
      "app.tasks.conformer_tasks",
      "app.tasks.cleanup_tasks",
      "app.tasks.analytics_tasks",
    ),
    # Celery Beat schedule for periodic cleanup tasks.
    beat_schedule={
      "cleanup-expired-templates-hourly": {
        "task": "cleanup.delete_expired_templates",
        "schedule": crontab(minute=0),  # Every hour at :00
        "options": {"expires": 3600},   # Discard if not executed within 1 hour
      },
      "analytics-monthly-rollup": {
        "task": "analytics.monthly_rollup",
        "schedule": crontab(minute=0, hour=2, day_of_month=1),  # 1st of each month at 02:00 UTC
        "options": {"expires": 86400},
      },
      "analytics-geoip-update": {
        "task": "analytics.geoip_update",
        "schedule": crontab(minute=0, hour=3, day_of_month="1,15"),  # 1st and 15th at 03:00 UTC
        "options": {"expires": 86400},
      },
    },
  )

  # Only force-import task modules in worker-like contexts.
  # Importing them in the Flask API process can pull in heavy RDKit modules.
  if flask_app is None or _env_bool("CELERY_IMPORT_TASKS", False):
    import app.tasks.conformer_tasks  # noqa: F401
    import app.tasks.cleanup_tasks    # noqa: F401
    import app.tasks.analytics_tasks  # noqa: F401
  return celery_app


# Default initialize from env so `celery -A app.tasks.celery_app.celery_app worker ...`
# works even without importing the Flask app factory.
init_celery(None)

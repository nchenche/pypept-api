"""Celery tasks for periodic cleanup of expired resources."""

from app.tasks.celery_app import celery_app
from app.services.structures import delete_expired_templates

from pypeptdb.log import get_logger

logger = get_logger(__name__)


@celery_app.task(name="cleanup.delete_expired_templates")
def task_delete_expired_templates() -> int:
    """Periodic task to clean up expired scaffold templates.

    This removes templates whose `expires_at` has passed, including:
    - Naturally expired templates (TTL elapsed)
    - Soft-deleted templates whose grace period has elapsed

    Returns the number of deleted templates.
    """
    logger.info("Running scheduled cleanup of expired templates...")
    try:
        count = delete_expired_templates()
        logger.info(f"Scheduled cleanup complete: {count} templates removed.")
        return count
    except Exception as exc:
        logger.exception(f"Error during scheduled template cleanup: {exc}")
        raise

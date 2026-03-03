"""Celery tasks for analytics rollup computation and GeoIP database updates."""
from __future__ import annotations

import io
import os
import shutil
import tarfile
import tempfile

import requests

from pypeptdb.log import get_logger

from app.services import analytics_service
from app.tasks.celery_app import celery_app

logger = get_logger(__name__)


@celery_app.task(name="analytics.monthly_rollup")
def aggregate_monthly_rollup(db_name: str = "pepedit", year: int | None = None, month: int | None = None) -> dict:
    """Compute and store the monthly analytics rollup.

    When *year*/*month* are omitted the task rolls up the **previous**
    calendar month.  The underlying service call is idempotent (upsert),
    so re-running the same month is safe.

    Scheduled via Celery beat on the 1st of every month at 02:00 UTC.
    """
    logger.info(
        "Starting monthly analytics rollup (db=%s, year=%s, month=%s)",
        db_name,
        year,
        month,
    )
    try:
        result = analytics_service.compute_monthly_rollup(
            db_name=db_name,
            year=year,
            month=month,
        )
        logger.info(
            "Monthly rollup complete for %s: %d events",
            result.get("period"),
            result.get("total_events", 0),
        )
        # Return a JSON-serialisable subset for the Celery result backend
        return {
            "period": result.get("period"),
            "total_events": result.get("total_events"),
            "unique_sessions": result.get("unique_sessions"),
        }
    except Exception:
        logger.exception("Monthly analytics rollup failed")
        raise


# ---------------------------------------------------------------------------
# GeoIP database auto-update
# ---------------------------------------------------------------------------

_MAXMIND_DOWNLOAD_URL = (
    "https://download.maxmind.com/geoip/databases/GeoLite2-City/download"
    "?suffix=tar.gz"
)


@celery_app.task(name="analytics.geoip_update")
def update_geoip_database() -> dict:
    """Download the latest GeoLite2-City database from MaxMind.

    Requires ``MAXMIND_ACCOUNT_ID`` and ``MAXMIND_LICENSE_KEY`` to be set.
    Uses HTTP Basic Auth per the current MaxMind download API.

    The downloaded ``.mmdb`` file is placed at ``GEOIP_DB_PATH`` and the
    in-memory reader is hot-reloaded so that subsequent lookups use the
    new data without a process restart.

    Scheduled via Celery beat every two weeks (1st and 15th at 03:00 UTC).
    """
    from app.config import Config

    account_id = Config.MAXMIND_ACCOUNT_ID
    license_key = Config.MAXMIND_LICENSE_KEY
    if not account_id or not license_key:
        logger.warning(
            "MAXMIND_ACCOUNT_ID and/or MAXMIND_LICENSE_KEY not set – skipping GeoIP update"
        )
        return {"status": "skipped", "reason": "missing credentials"}

    dest_path = Config.GEOIP_DB_PATH

    logger.info("Downloading GeoLite2-City database…")

    try:
        resp = requests.get(
            _MAXMIND_DOWNLOAD_URL,
            auth=(account_id, license_key),
            timeout=120,
            stream=True,
        )
        resp.raise_for_status()

        # Extract .mmdb from the tar.gz archive into a temp file first,
        # then atomically move it into place to avoid corrupting the
        # reader while it's in use.
        with tarfile.open(fileobj=io.BytesIO(resp.content), mode="r:gz") as tar:
            mmdb_member = None
            for member in tar.getmembers():
                if member.name.endswith(".mmdb"):
                    mmdb_member = member
                    break

            if mmdb_member is None:
                raise RuntimeError("No .mmdb file found in archive")

            extracted = tar.extractfile(mmdb_member)
            if extracted is None:
                raise RuntimeError("Could not extract .mmdb from archive")

            # Write to a temp file in the same directory as dest
            dest_dir = os.path.dirname(dest_path) or "."
            os.makedirs(dest_dir, exist_ok=True)

            fd, tmp_path = tempfile.mkstemp(suffix=".mmdb", dir=dest_dir)
            try:
                with os.fdopen(fd, "wb") as tmp:
                    shutil.copyfileobj(extracted, tmp)
                # Atomic rename
                os.replace(tmp_path, dest_path)
            except Exception:
                # Clean up temp file on failure
                try:
                    os.unlink(tmp_path)
                except OSError:
                    pass
                raise

        logger.info("GeoLite2-City database updated at %s", dest_path)

        # Hot-reload the in-memory reader
        reloaded = analytics_service.reload_geoip_reader()
        logger.info("GeoIP reader reloaded: %s", reloaded)

        return {"status": "updated", "path": dest_path, "reader_reloaded": reloaded}

    except Exception:
        logger.exception("Failed to update GeoLite2 database")
        raise

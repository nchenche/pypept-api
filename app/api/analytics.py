"""Analytics API blueprint and request-timing middleware.

Blueprint routes:
  POST /event  — ingest an analytics event (returns 204)
  GET  /summary — aggregated analytics data

The ``register_timing_middleware`` function installs ``before_request`` /
``after_request`` hooks on the Flask *app* (not the blueprint) so that
request duration is available globally.
"""
from __future__ import annotations

import time
from datetime import datetime, timezone

from flask import Blueprint, g, jsonify, request

from app.services import analytics_service
from app.services.utils import get_client_ip, get_session_id_from_request

from pypeptdb.log import get_logger

logger = get_logger(__name__)

bp = Blueprint("analytics", __name__)

# ---------------------------------------------------------------------------
# POST /event — ingest analytics event
# ---------------------------------------------------------------------------


@bp.route("/event", methods=["POST"])
def record_event_route():
    """Record an analytics event.

    JSON body:
      - type: str (required) — one of the allowed event types
      - path: str (optional) — for page_view events
      - session_id: str (optional)
      - metadata: dict (optional) — arbitrary key-value pairs
      - db_name: str (optional, default: pepedit)

    Returns 204 on success, 400 on validation error.
    """
    payload = request.get_json(silent=True) or {}

    event_type = payload.get("type")
    if not event_type:
        return _error(400, "Missing required field 'type'")

    path = payload.get("path")
    metadata = payload.get("metadata")
    db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"
    session_id = get_session_id_from_request(payload)
    ip = get_client_ip()

    try:
        analytics_service.record_event(
            event_type=event_type,
            ip=ip,
            session_id=session_id,
            path=path,
            metadata=metadata if isinstance(metadata, dict) else None,
            db_name=db_name,
            user_agent=request.headers.get("User-Agent"),
        )
    except ValueError as exc:
        return _error(400, str(exc))
    except Exception:
        logger.exception("Failed to record analytics event")
        return _error(500, "Internal error recording event")

    return "", 204


# ---------------------------------------------------------------------------
# GET /summary — query aggregated analytics
# ---------------------------------------------------------------------------


@bp.route("/summary", methods=["GET"])
def summary_route():
    """Return aggregated analytics data.

    Query params:
      - from: ISO date string (optional)
      - to: ISO date string (optional)
      - event_type: str (optional) — filter by event type
      - scope: recent | all_time (default: recent)
      - db_name: str (default: pepedit)
    """
    db_name = request.args.get("db_name") or "pepedit"
    scope = request.args.get("scope", "recent")
    event_type = request.args.get("event_type")

    from_raw = request.args.get("from")
    to_raw = request.args.get("to")

    from_date = _parse_date(from_raw)
    to_date = _parse_date(to_raw)

    if from_raw and from_date is None:
        return _error(400, f"Invalid 'from' date: {from_raw}")
    if to_raw and to_date is None:
        return _error(400, f"Invalid 'to' date: {to_raw}")

    try:
        data = analytics_service.get_summary(
            db_name=db_name,
            from_date=from_date,
            to_date=to_date,
            event_type=event_type,
            scope=scope,
        )
    except Exception:
        logger.exception("Failed to compute analytics summary")
        return _error(500, "Internal error computing summary")

    return (
        jsonify(
            {
                "status": "success",
                "data": data,
                "meta": {"timestamp": datetime.now(timezone.utc).isoformat()},
            }
        ),
        200,
    )


# ---------------------------------------------------------------------------
# Request-timing middleware (installed on the app, not the blueprint)
# ---------------------------------------------------------------------------

# Endpoints to exclude from automatic error tracking
_EXCLUDED_PREFIXES = ("/api/analytics", "/status")

# Client error codes worth tracking (input validation issues)
_TRACKED_CLIENT_ERRORS = {400, 422}


def register_timing_middleware(app):
    """Install before/after hooks that measure request duration.

    - Adds ``X-Response-Time`` header to every response.
    - For 5xx responses on non-excluded endpoints, records an ``error``
      analytics event automatically.
    - For 400/422 responses, records an ``error`` event (useful for
      tracking input validation failures without noise from 404s).
    """

    @app.before_request
    def _start_timer():
        g.request_start_time = time.perf_counter()

    @app.after_request
    def _record_timing(response):
        start = getattr(g, "request_start_time", None)
        if start is None:
            return response

        duration_ms = (time.perf_counter() - start) * 1000
        response.headers["X-Response-Time"] = f"{duration_ms:.1f}ms"

        path = request.path or ""
        # Skip analytics/status endpoints to avoid recursion
        if any(path.startswith(p) for p in _EXCLUDED_PREFIXES):
            return response

        status = response.status_code
        is_server_error = status >= 500
        is_tracked_client_error = status in _TRACKED_CLIENT_ERRORS

        if is_server_error or is_tracked_client_error:
            ua = request.headers.get("User-Agent")
            ip = get_client_ip()
            # Record error event with timing
            try:
                analytics_service.record_event(
                    event_type="error",
                    ip=ip,
                    session_id=None,
                    path=path,
                    metadata={
                        "status_code": status,
                        "method": request.method,
                        "endpoint": request.endpoint,
                    },
                    duration_ms=duration_ms,
                    user_agent=ua,
                )
            except Exception:
                logger.debug("Failed to record error event", exc_info=True)
        else:
            # Record api_request for all successful responses
            try:
                analytics_service.record_event(
                    event_type="api_request",
                    ip=get_client_ip(),
                    session_id=get_session_id_from_request(),
                    path=path,
                    metadata={
                        "method": request.method,
                        "status_code": status,
                    },
                    duration_ms=duration_ms,
                    user_agent=request.headers.get("User-Agent"),
                )
            except Exception:
                logger.debug("Failed to record api_request event", exc_info=True)

        return response


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _error(status_code: int, message: str):
    return (
        jsonify(
            {
                "status": "error",
                "message": message,
                "meta": {
                    "timestamp": datetime.now(timezone.utc).isoformat(),
                    "error_code": status_code,
                },
            }
        ),
        status_code,
    )


def _parse_date(raw: str | None) -> datetime | None:
    if not raw:
        return None
    try:
        # Support YYYY-MM-DD or full ISO
        if len(raw) == 10:
            return datetime.strptime(raw, "%Y-%m-%d").replace(tzinfo=timezone.utc)
        return datetime.fromisoformat(raw.replace("Z", "+00:00"))
    except Exception:
        return None

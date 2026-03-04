"""Lightweight, cookie-free analytics service.

Stores events in ``analytics_events`` (raw, with TTL) and aggregated
monthly summaries in ``analytics_rollups`` (permanent).

Geo-location is resolved server-side using MaxMind GeoLite2 when the
``.mmdb`` database file is available.  If absent, events are stored
without geo data and a warning is logged once.
"""
from __future__ import annotations

import re
import threading
from datetime import datetime, timedelta, timezone
from typing import Any
from urllib.parse import urlparse

from pymongo import ASCENDING, DESCENDING
from pymongo.errors import PyMongoError

from pypeptdb.database.utils.db_connection import get_db
from pypeptdb.log import get_logger

logger = get_logger(__name__)

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

VALID_EVENT_TYPES: set[str] = {
    "page_view",
    "api_request",
    "conformer_generation",
    "conformer_completed",
    "monomer_create",
    "session_created",
    "session_recovered",
    "pdb_upload",
    "secondary_structure",
    "error",
}

_MAX_PATH_LENGTH = 500

# ---------------------------------------------------------------------------
# GeoIP reader (lazy, thread-safe singleton)
# ---------------------------------------------------------------------------

_geoip_lock = threading.Lock()
_geoip_reader: Any = None  # geoip2.database.Reader | None
_geoip_checked = False


def _load_geoip_reader() -> Any:
    """Return the cached GeoIP reader, loading it on first call.

    Returns ``None`` when the ``.mmdb`` file is absent or ``geoip2`` is not
    installed.  Logs a warning exactly once per process lifetime.
    """
    global _geoip_reader, _geoip_checked

    if _geoip_checked:
        return _geoip_reader

    with _geoip_lock:
        if _geoip_checked:
            return _geoip_reader

        try:
            from app.config import Config

            db_path = Config.GEOIP_DB_PATH

            import geoip2.database

            _geoip_reader = geoip2.database.Reader(db_path)
            logger.info("GeoIP database loaded from %s", db_path)
        except FileNotFoundError:
            logger.warning(
                "GeoIP database not found at %s – geo data will be omitted",
                db_path,
            )
            _geoip_reader = None
        except Exception as exc:
            logger.warning("Failed to load GeoIP database: %s", exc)
            _geoip_reader = None
        finally:
            _geoip_checked = True

    return _geoip_reader


def resolve_geo(ip: str) -> dict[str, str | None] | None:
    """Resolve *ip* to ``{country, country_code, city}`` or ``None``."""
    reader = _load_geoip_reader()
    if reader is None or not ip:
        return None

    try:
        resp = reader.city(ip)
        return {
            "country": resp.country.name,
            "country_code": resp.country.iso_code,
            "city": resp.city.name,
        }
    except Exception:
        # Private / reserved / malformed IPs → no geo
        return None


def reload_geoip_reader() -> bool:
    """Close the current reader and force a reload on next lookup.

    Call this after the ``.mmdb`` file has been updated on disk.
    Returns ``True`` if a new reader was loaded successfully.
    """
    global _geoip_reader, _geoip_checked

    with _geoip_lock:
        old = _geoip_reader
        _geoip_reader = None
        _geoip_checked = False
        if old is not None:
            try:
                old.close()
            except Exception:
                pass

    # Trigger immediate reload
    return _load_geoip_reader() is not None


# ---------------------------------------------------------------------------
# Path sanitisation
# ---------------------------------------------------------------------------


def _sanitize_path(path: str | None) -> str | None:
    if not path:
        return None
    # Strip query string and fragment
    parsed = urlparse(path)
    clean = parsed.path or "/"
    return clean[:_MAX_PATH_LENGTH]


# ---------------------------------------------------------------------------
# User-Agent parsing (lightweight, no external deps)
# ---------------------------------------------------------------------------

# Patterns are intentionally simple — we only need category-level data,
# not exact version strings.  Order matters: first match wins.
_BROWSER_PATTERNS: list[tuple[str, re.Pattern[str]]] = [
    ("Edge", re.compile(r"Edg(?:e|A)?/", re.I)),
    ("Chrome", re.compile(r"Chrome/", re.I)),
    ("Firefox", re.compile(r"Firefox/", re.I)),
    ("Safari", re.compile(r"Safari/", re.I)),
    ("Opera", re.compile(r"OPR/|Opera/", re.I)),
]

_OS_PATTERNS: list[tuple[str, re.Pattern[str]]] = [
    ("Windows", re.compile(r"Windows", re.I)),
    ("macOS", re.compile(r"Macintosh|Mac OS", re.I)),
    ("Linux", re.compile(r"Linux", re.I)),
    ("Android", re.compile(r"Android", re.I)),
    ("iOS", re.compile(r"iPhone|iPad|iPod", re.I)),
]


def parse_user_agent(ua: str | None) -> dict[str, str] | None:
    """Extract browser and OS category from a User-Agent string.

    Returns ``{"browser": "Chrome", "os": "Windows"}`` or ``None``.
    Only stores the category name — no version, no raw string.
    """
    if not ua:
        return None

    browser = "Other"
    for name, pat in _BROWSER_PATTERNS:
        if pat.search(ua):
            browser = name
            break

    os_name = "Other"
    for name, pat in _OS_PATTERNS:
        if pat.search(ua):
            os_name = name
            break

    return {"browser": browser, "os": os_name}


# ---------------------------------------------------------------------------
# Core write
# ---------------------------------------------------------------------------


def _get_analytics_config() -> tuple[str, str, int]:
    """Return (collection_name, rollups_collection_name, ttl_days)."""
    try:
        from app.config import Config

        return (
            Config.ANALYTICS_COLLECTION,
            Config.ANALYTICS_ROLLUPS_COLLECTION,
            Config.ANALYTICS_TTL_DAYS,
        )
    except Exception:
        return "analytics_events", "analytics_rollups", 90


def record_event(
    event_type: str,
    ip: str | None = None,
    session_id: str | None = None,
    path: str | None = None,
    metadata: dict | None = None,
    db_name: str = "pepedit",
    *,
    duration_ms: float | None = None,
    user_agent: str | None = None,
) -> str:
    """Validate, enrich and insert an analytics event.

    Returns the inserted ``_id`` as a string.
    Raises ``ValueError`` for unknown event types.
    """
    if event_type not in VALID_EVENT_TYPES:
        raise ValueError(
            f"Unknown event type '{event_type}'. "
            f"Valid types: {', '.join(sorted(VALID_EVENT_TYPES))}"
        )

    coll_name, _, _ = _get_analytics_config()
    db = get_db(name=db_name)
    coll = db[coll_name]

    doc: dict[str, Any] = {
        "type": event_type,
        "timestamp": datetime.now(timezone.utc),
    }

    if ip:
        doc["ip"] = ip
        geo = resolve_geo(ip)
        if geo:
            doc["geo"] = geo

    if session_id:
        doc["session_id"] = session_id
    if path:
        doc["path"] = _sanitize_path(path)
    if metadata and isinstance(metadata, dict):
        doc["metadata"] = metadata
    if duration_ms is not None:
        doc["duration_ms"] = round(duration_ms, 2)

    # Parsed UA — only category-level, not the raw string
    client_info = parse_user_agent(user_agent)
    if client_info:
        doc["client_info"] = client_info

    result = coll.insert_one(doc)
    return str(result.inserted_id)


# ---------------------------------------------------------------------------
# Indexes (idempotent — safe to call on every startup)
# ---------------------------------------------------------------------------


def ensure_indexes(db_name: str = "pepedit") -> None:
    """Create required indexes on analytics collections."""
    coll_name, rollups_name, ttl_days = _get_analytics_config()
    db = get_db(name=db_name)

    events = db[coll_name]

    # Compound index for type+time range queries
    events.create_index(
        [("type", ASCENDING), ("timestamp", ASCENDING)],
        name="ix_type_timestamp",
        background=True,
    )

    # TTL index — auto-delete raw events after N days
    ttl_seconds = ttl_days * 86400
    try:
        events.create_index(
            [("timestamp", ASCENDING)],
            name="ix_ttl_timestamp",
            expireAfterSeconds=ttl_seconds,
            background=True,
        )
    except PyMongoError:
        # Index may already exist with a different TTL — drop and recreate.
        try:
            events.drop_index("ix_ttl_timestamp")
            events.create_index(
                [("timestamp", ASCENDING)],
                name="ix_ttl_timestamp",
                expireAfterSeconds=ttl_seconds,
                background=True,
            )
        except PyMongoError as exc:
            logger.warning("Could not set TTL index: %s", exc)

    # Geo aggregation index
    events.create_index(
        [("geo.country_code", ASCENDING)],
        name="ix_geo_country",
        background=True,
    )

    # Rollups — unique period index (no TTL — permanent)
    rollups = db[rollups_name]
    rollups.create_index(
        [("period", ASCENDING)],
        name="ix_period",
        unique=True,
        background=True,
    )

    logger.info("Analytics indexes ensured on db=%s", db_name)


# ---------------------------------------------------------------------------
# Summary / query
# ---------------------------------------------------------------------------


def get_summary(
    db_name: str = "pepedit",
    from_date: datetime | None = None,
    to_date: datetime | None = None,
    event_type: str | None = None,
    scope: str = "recent",
) -> dict[str, Any]:
    """Return aggregated analytics data.

    *scope* controls the data source:
    - ``recent`` — query raw ``analytics_events`` only (within TTL window)
    - ``all_time`` — sum all ``analytics_rollups`` + un-rolled-up raw events
    - ``range`` — date-bounded; uses rollups for full months, raw for partials
    """
    coll_name, rollups_name, _ = _get_analytics_config()
    db = get_db(name=db_name)

    if scope == "all_time":
        return _summary_all_time(db, coll_name, rollups_name, event_type)
    else:
        # "recent" and "range" both hit raw events with optional date filters
        return _summary_raw(
            db, coll_name, from_date, to_date, event_type
        )


def _summary_raw(
    db: Any,
    coll_name: str,
    from_date: datetime | None,
    to_date: datetime | None,
    event_type: str | None,
) -> dict[str, Any]:
    """Aggregate directly from raw events."""
    coll = db[coll_name]

    match: dict[str, Any] = {}
    ts_filter: dict[str, Any] = {}
    if from_date:
        ts_filter["$gte"] = from_date
    if to_date:
        ts_filter["$lte"] = to_date
    if ts_filter:
        match["timestamp"] = ts_filter
    if event_type:
        match["type"] = event_type

    pipeline: list[dict[str, Any]] = []
    if match:
        pipeline.append({"$match": match})

    pipeline.append(
        {
            "$facet": {
                "totals": [
                    {
                        "$group": {
                            "_id": "$type",
                            "count": {"$sum": 1},
                            "unique_sessions": {"$addToSet": "$session_id"},
                            "unique_ips": {"$addToSet": "$ip"},
                        }
                    }
                ],
                "by_day": [
                    {
                        "$group": {
                            "_id": {
                                "date": {
                                    "$dateToString": {
                                        "format": "%Y-%m-%d",
                                        "date": "$timestamp",
                                    }
                                },
                                "type": "$type",
                            },
                            "count": {"$sum": 1},
                        }
                    },
                    {"$sort": {"_id.date": 1}},
                ],
                "top_countries": [
                    {"$match": {
                        "geo.country_code": {"$ne": None},
                        "session_id": {"$ne": None},
                    }},
                    {
                        "$group": {
                            "_id": "$geo.country_code",
                            "country": {"$first": "$geo.country"},
                            "_sessions": {"$addToSet": "$session_id"},
                            "_ips": {"$addToSet": "$ip"},
                        }
                    },
                    {
                        "$project": {
                            "country": 1,
                            "visitors": {"$size": "$_sessions"},
                            "unique_ips": {"$size": "$_ips"},
                        }
                    },
                    {"$sort": {"visitors": -1}},
                    {"$limit": 10},
                ],
                "top_paths": [
                    {"$match": {"type": "page_view", "path": {"$ne": None}}},
                    {
                        "$group": {
                            "_id": "$path",
                            "count": {"$sum": 1},
                        }
                    },
                    {"$sort": {"count": -1}},
                    {"$limit": 10},
                ],
                # --- Conformer generation stats ---
                "conformer_stats": [
                    {"$match": {"type": "conformer_completed"}},
                    {
                        "$group": {
                            "_id": None,
                            "total": {"$sum": 1},
                            "success_count": {
                                "$sum": {
                                    "$cond": [
                                        {"$eq": ["$metadata.status", "success"]},
                                        1,
                                        0,
                                    ]
                                }
                            },
                            "min_duration_s": {"$min": "$metadata.duration_s"},
                            "avg_duration_s": {"$avg": "$metadata.duration_s"},
                            "max_duration_s": {"$max": "$metadata.duration_s"},
                            "avg_peptide_length": {"$avg": "$metadata.biln_length"},
                        }
                    },
                ],
                # --- Conformer constraint type breakdown ---
                "conformer_constraints": [
                    {"$match": {"type": "conformer_completed"}},
                    {
                        "$group": {
                            "_id": "$metadata.constraint_type",
                            "count": {"$sum": 1},
                        }
                    },
                ],
                # --- Browser / OS distribution ---
                "browsers": [
                    {"$match": {"client_info.browser": {"$ne": None}}},
                    {
                        "$group": {
                            "_id": "$client_info.browser",
                            "count": {"$sum": 1},
                        }
                    },
                    {"$sort": {"count": -1}},
                    {"$limit": 10},
                ],
                "operating_systems": [
                    {"$match": {"client_info.os": {"$ne": None}}},
                    {
                        "$group": {
                            "_id": "$client_info.os",
                            "count": {"$sum": 1},
                        }
                    },
                    {"$sort": {"count": -1}},
                    {"$limit": 10},
                ],
                # --- Error breakdown by status code ---
                "error_breakdown": [
                    {"$match": {"type": "error", "metadata.status_code": {"$ne": None}}},
                    {
                        "$group": {
                            "_id": "$metadata.status_code",
                            "count": {"$sum": 1},
                            "endpoints": {"$addToSet": "$metadata.endpoint"},
                        }
                    },
                    {"$sort": {"count": -1}},
                ],
                # --- PDB upload source breakdown ---
                "pdb_sources": [
                    {"$match": {"type": "pdb_upload"}},
                    {
                        "$group": {
                            "_id": "$metadata.source",
                            "count": {"$sum": 1},
                        }
                    },
                ],
                # --- Secondary structure usage ---
                "secondary_structure": [
                    {"$match": {"type": "secondary_structure"}},
                    {
                        "$group": {
                            "_id": "$metadata.action",
                            "count": {"$sum": 1},
                            "avg_seq_length": {"$avg": "$metadata.seq_length"},
                        }
                    },
                ],
            }
        }
    )

    results = list(coll.aggregate(pipeline))
    facets = results[0] if results else {}

    # Flatten totals
    event_counts: dict[str, int] = {}
    all_sessions: set[str] = set()
    all_ips: set[str] = set()
    total = 0
    for row in facets.get("totals", []):
        t = row["_id"]
        c = row["count"]
        event_counts[t] = c
        total += c
        all_sessions.update(s for s in row.get("unique_sessions", []) if s)
        all_ips.update(i for i in row.get("unique_ips", []) if i)

    # Flatten by_day
    by_day: dict[str, dict[str, int]] = {}
    for row in facets.get("by_day", []):
        d = row["_id"]["date"]
        t = row["_id"]["type"]
        by_day.setdefault(d, {})[t] = row["count"]

    # Top countries (unique visitors per country, not event count)
    top_countries = [
        {
            "country_code": r["_id"],
            "country": r.get("country"),
            "visitors": r["visitors"],
            "unique_ips": r["unique_ips"],
        }
        for r in facets.get("top_countries", [])
    ]

    # Top paths
    top_paths = [
        {"path": r["_id"], "count": r["count"]}
        for r in facets.get("top_paths", [])
    ]

    # Conformer stats
    conf_row = (facets.get("conformer_stats") or [{}])
    conf_data = conf_row[0] if conf_row else {}
    conf_data.pop("_id", None)
    conformer_stats = None
    if conf_data.get("total"):
        # Constraint breakdown
        constraint_counts: dict[str, int] = {}
        for r in facets.get("conformer_constraints", []):
            ct = r["_id"] or "none"
            constraint_counts[ct] = r["count"]

        conformer_stats = {
            "total": conf_data["total"],
            "success_count": conf_data.get("success_count", 0),
            "success_rate": round(conf_data.get("success_count", 0) / conf_data["total"], 3),
            "duration_s": {
                "min": round(conf_data["min_duration_s"], 2) if conf_data.get("min_duration_s") is not None else None,
                "avg": round(conf_data["avg_duration_s"], 2) if conf_data.get("avg_duration_s") is not None else None,
                "max": round(conf_data["max_duration_s"], 2) if conf_data.get("max_duration_s") is not None else None,
            },
            "avg_peptide_length": round(conf_data["avg_peptide_length"], 1) if conf_data.get("avg_peptide_length") is not None else None,
            "constraint_types": constraint_counts,
        }

    # Browser / OS distribution
    browsers = [
        {"browser": r["_id"], "count": r["count"]}
        for r in facets.get("browsers", [])
    ]
    operating_systems = [
        {"os": r["_id"], "count": r["count"]}
        for r in facets.get("operating_systems", [])
    ]

    # Error breakdown
    error_breakdown = [
        {
            "status_code": r["_id"],
            "count": r["count"],
            "endpoints": [e for e in r.get("endpoints", []) if e][:5],
        }
        for r in facets.get("error_breakdown", [])
    ]

    # PDB upload sources
    pdb_sources = {
        r["_id"]: r["count"] for r in facets.get("pdb_sources", []) if r["_id"]
    }

    # Secondary structure usage
    ss_usage = {}
    for r in facets.get("secondary_structure", []):
        action = r["_id"] or "unknown"
        ss_usage[action] = {
            "count": r["count"],
            "avg_seq_length": round(r["avg_seq_length"], 1) if r.get("avg_seq_length") else None,
        }

    return {
        "total_events": total,
        "event_counts": event_counts,
        "unique_sessions": len(all_sessions),
        "unique_ips": len(all_ips),
        "by_day": by_day,
        "top_countries": top_countries,
        "top_paths": top_paths,
        "conformer_stats": conformer_stats,
        "browsers": browsers,
        "operating_systems": operating_systems,
        "error_breakdown": error_breakdown,
        "pdb_sources": pdb_sources or None,
        "secondary_structure": ss_usage or None,
    }


def _summary_all_time(
    db: Any,
    coll_name: str,
    rollups_name: str,
    event_type: str | None,
) -> dict[str, Any]:
    """Sum all permanent rollups + un-rolled-up raw events."""
    rollups_coll = db[rollups_name]

    # Grab every rollup doc
    rollup_docs = list(rollups_coll.find().sort("period", ASCENDING))

    # Also get raw summary for events not yet rolled up
    # (i.e. from the start of the current month onward)
    now = datetime.now(timezone.utc)
    current_month_start = now.replace(day=1, hour=0, minute=0, second=0, microsecond=0)
    raw_summary = _summary_raw(db, coll_name, current_month_start, None, event_type)

    # Accumulate rollup totals
    total_events = raw_summary["total_events"]
    event_counts: dict[str, int] = dict(raw_summary["event_counts"])
    all_countries: dict[str, int] = {}
    all_paths: dict[str, int] = {}
    total_sessions = raw_summary["unique_sessions"]
    total_ips = raw_summary["unique_ips"]
    total_verified_emails = 0

    for doc in rollup_docs:
        total_events += doc.get("total_events", 0)

        for etype, cnt in doc.get("event_counts", {}).items():
            if event_type and etype != event_type:
                continue
            event_counts[etype] = event_counts.get(etype, 0) + cnt

        total_sessions += doc.get("unique_sessions", 0)
        total_ips += doc.get("unique_ips", 0)
        total_verified_emails += doc.get("unique_verified_emails", 0)

        for cc, cnt in doc.get("countries", {}).items():
            all_countries[cc] = all_countries.get(cc, 0) + cnt

        for p, cnt in doc.get("top_paths", {}).items():
            all_paths[p] = all_paths.get(p, 0) + cnt

    # Sort top items
    top_countries = sorted(
        [{"country_code": k, "visitors": v} for k, v in all_countries.items()],
        key=lambda x: x["visitors"],
        reverse=True,
    )[:10]

    top_paths = sorted(
        [{"path": k, "count": v} for k, v in all_paths.items()],
        key=lambda x: x["count"],
        reverse=True,
    )[:10]

    # Conformer success rate across rollups
    conf_total = 0
    conf_success = 0
    total_duration = 0.0
    duration_count = 0
    global_min_dur: float | None = None
    global_max_dur: float | None = None
    total_peptide_len = 0.0
    peptide_len_count = 0
    all_constraint_types: dict[str, int] = {}

    # Accumulated new breakdowns
    all_browsers: dict[str, int] = {}
    all_os: dict[str, int] = {}
    all_errors: dict[str, int] = {}
    all_pdb: dict[str, int] = {}
    all_ss: dict[str, dict[str, Any]] = {}  # action -> {count, total_seq_len}

    for doc in rollup_docs:
        conf_total += doc.get("conformer_completed", 0)
        conf_success += doc.get("conformer_success_count", 0)
        if doc.get("avg_conformer_duration_s") and doc.get("conformer_completed", 0):
            total_duration += doc["avg_conformer_duration_s"] * doc["conformer_completed"]
            duration_count += doc["conformer_completed"]
        doc_min = doc.get("min_conformer_duration_s")
        if doc_min is not None:
            global_min_dur = min(global_min_dur, doc_min) if global_min_dur is not None else doc_min
        doc_max = doc.get("max_conformer_duration_s")
        if doc_max is not None:
            global_max_dur = max(global_max_dur, doc_max) if global_max_dur is not None else doc_max
        doc_avg_plen = doc.get("avg_peptide_length")
        doc_conf = doc.get("conformer_completed", 0)
        if doc_avg_plen is not None and doc_conf:
            total_peptide_len += doc_avg_plen * doc_conf
            peptide_len_count += doc_conf
        for ct, cnt in doc.get("conformer_constraint_types", {}).items():
            all_constraint_types[ct] = all_constraint_types.get(ct, 0) + cnt

        for b, cnt in doc.get("browsers", {}).items():
            all_browsers[b] = all_browsers.get(b, 0) + cnt
        for o, cnt in doc.get("operating_systems", {}).items():
            all_os[o] = all_os.get(o, 0) + cnt
        for sc, cnt in doc.get("error_by_status", {}).items():
            all_errors[sc] = all_errors.get(sc, 0) + cnt
        for src, cnt in doc.get("pdb_sources", {}).items():
            all_pdb[src] = all_pdb.get(src, 0) + cnt
        for action, info in doc.get("secondary_structure", {}).items():
            existing = all_ss.get(action, {"count": 0, "total_seq_len": 0.0})
            c = info.get("count", 0)
            existing["count"] += c
            avg_len = info.get("avg_seq_length")
            if avg_len is not None:
                existing["total_seq_len"] += avg_len * c
            all_ss[action] = existing

    # Merge current-month raw conformer_stats into accumulated totals
    raw_conf = raw_summary.get("conformer_stats")
    if raw_conf:
        conf_total += raw_conf.get("total", 0)
        conf_success += raw_conf.get("success_count", 0)
        dur = raw_conf.get("duration_s") or {}
        raw_avg = dur.get("avg")
        raw_count = raw_conf.get("total", 0)
        if raw_avg is not None and raw_count:
            total_duration += raw_avg * raw_count
            duration_count += raw_count
        raw_min = dur.get("min")
        if raw_min is not None:
            global_min_dur = min(global_min_dur, raw_min) if global_min_dur is not None else raw_min
        raw_max = dur.get("max")
        if raw_max is not None:
            global_max_dur = max(global_max_dur, raw_max) if global_max_dur is not None else raw_max
        raw_avg_plen = raw_conf.get("avg_peptide_length")
        if raw_avg_plen is not None and raw_count:
            total_peptide_len += raw_avg_plen * raw_count
            peptide_len_count += raw_count
        for ct, cnt in (raw_conf.get("constraint_types") or {}).items():
            all_constraint_types[ct] = all_constraint_types.get(ct, 0) + cnt

    # Merge current-month raw into accumulated breakdowns
    for entry in raw_summary.get("browsers", []):
        b = entry["browser"]
        all_browsers[b] = all_browsers.get(b, 0) + entry["count"]
    for entry in raw_summary.get("operating_systems", []):
        o = entry["os"]
        all_os[o] = all_os.get(o, 0) + entry["count"]
    for entry in raw_summary.get("error_breakdown", []):
        sc = str(entry["status_code"])
        all_errors[sc] = all_errors.get(sc, 0) + entry["count"]
    for src, cnt in (raw_summary.get("pdb_sources") or {}).items():
        all_pdb[src] = all_pdb.get(src, 0) + cnt
    for action, info in (raw_summary.get("secondary_structure") or {}).items():
        existing = all_ss.get(action, {"count": 0, "total_seq_len": 0.0})
        c = info.get("count", 0)
        existing["count"] += c
        avg_len = info.get("avg_seq_length")
        if avg_len is not None:
            existing["total_seq_len"] += avg_len * c
        all_ss[action] = existing

    # Format accumulated breakdowns for output
    top_browsers = sorted(
        [{"browser": k, "count": v} for k, v in all_browsers.items()],
        key=lambda x: x["count"], reverse=True,
    )[:10]
    top_os = sorted(
        [{"os": k, "count": v} for k, v in all_os.items()],
        key=lambda x: x["count"], reverse=True,
    )[:10]
    error_breakdown = sorted(
        [{"status_code": int(k), "count": v} for k, v in all_errors.items()],
        key=lambda x: x["count"], reverse=True,
    )
    ss_summary = {}
    for action, info in all_ss.items():
        c = info["count"]
        ss_summary[action] = {
            "count": c,
            "avg_seq_length": round(info["total_seq_len"] / c, 1) if c else None,
        }

    return {
        "scope": "all_time",
        "total_events": total_events,
        "event_counts": event_counts,
        "unique_sessions_approx": total_sessions,
        "unique_ips_approx": total_ips,
        "unique_verified_emails": total_verified_emails,
        "top_countries": top_countries,
        "top_paths": top_paths,
        "conformer_stats": {
            "total": conf_total,
            "success_count": conf_success,
            "success_rate": round(conf_success / conf_total, 3) if conf_total else None,
            "duration_s": {
                "min": round(global_min_dur, 2) if global_min_dur is not None else None,
                "avg": round(total_duration / duration_count, 2) if duration_count else None,
                "max": round(global_max_dur, 2) if global_max_dur is not None else None,
            },
            "avg_peptide_length": round(total_peptide_len / peptide_len_count, 1) if peptide_len_count else None,
            "constraint_types": all_constraint_types,
        } if conf_total else None,
        "browsers": top_browsers,
        "operating_systems": top_os,
        "error_breakdown": error_breakdown,
        "pdb_sources": all_pdb or None,
        "secondary_structure": ss_summary or None,
        "rollup_count": len(rollup_docs),
        "current_month_raw": raw_summary,
    }


# ---------------------------------------------------------------------------
# Monthly rollup computation
# ---------------------------------------------------------------------------


def compute_monthly_rollup(
    db_name: str = "pepedit",
    year: int | None = None,
    month: int | None = None,
) -> dict[str, Any]:
    """Aggregate raw events for the given month into a rollup document.

    If *year*/*month* are omitted, defaults to the **previous** month.
    The result is upserted into ``analytics_rollups`` (idempotent).
    """
    now = datetime.now(timezone.utc)
    if year is None or month is None:
        # Default: previous month
        first_of_this_month = now.replace(
            day=1, hour=0, minute=0, second=0, microsecond=0
        )
        last_month = first_of_this_month - timedelta(days=1)
        year = last_month.year
        month = last_month.month

    period_start = datetime(year, month, 1, tzinfo=timezone.utc)
    if month == 12:
        period_end = datetime(year + 1, 1, 1, tzinfo=timezone.utc)
    else:
        period_end = datetime(year, month + 1, 1, tzinfo=timezone.utc)

    period_str = f"{year:04d}-{month:02d}"

    coll_name, rollups_name, _ = _get_analytics_config()
    db = get_db(name=db_name)
    events_coll = db[coll_name]
    rollups_coll = db[rollups_name]

    match = {"timestamp": {"$gte": period_start, "$lt": period_end}}

    # --- Main aggregation ---
    pipeline = [
        {"$match": match},
        {
            "$facet": {
                "totals": [
                    {
                        "$group": {
                            "_id": "$type",
                            "count": {"$sum": 1},
                        }
                    }
                ],
                "uniques": [
                    {
                        "$group": {
                            "_id": None,
                            "unique_sessions": {"$addToSet": "$session_id"},
                            "unique_ips": {"$addToSet": "$ip"},
                            "total": {"$sum": 1},
                        }
                    }
                ],
                "countries": [
                    {"$match": {
                        "geo.country_code": {"$ne": None},
                        "session_id": {"$ne": None},
                    }},
                    {
                        "$group": {
                            "_id": "$geo.country_code",
                            "_sessions": {"$addToSet": "$session_id"},
                        }
                    },
                    {
                        "$project": {
                            "visitors": {"$size": "$_sessions"},
                        }
                    },
                ],
                "paths": [
                    {"$match": {"type": "page_view", "path": {"$ne": None}}},
                    {"$group": {"_id": "$path", "count": {"$sum": 1}}},
                    {"$sort": {"count": -1}},
                    {"$limit": 50},
                ],
                "conformer_stats": [
                    {"$match": {"type": "conformer_completed"}},
                    {
                        "$group": {
                            "_id": None,
                            "total": {"$sum": 1},
                            "success": {
                                "$sum": {
                                    "$cond": [
                                        {"$eq": ["$metadata.status", "success"]},
                                        1,
                                        0,
                                    ]
                                }
                            },
                            "min_duration": {"$min": "$metadata.duration_s"},
                            "avg_duration": {"$avg": "$metadata.duration_s"},
                            "max_duration": {"$max": "$metadata.duration_s"},
                            "avg_peptide_length": {"$avg": "$metadata.biln_length"},
                        }
                    },
                ],
                "conformer_constraints": [
                    {"$match": {"type": "conformer_completed"}},
                    {
                        "$group": {
                            "_id": "$metadata.constraint_type",
                            "count": {"$sum": 1},
                        }
                    },
                ],
                "timing": [
                    {"$match": {"duration_ms": {"$ne": None}}},
                    {
                        "$group": {
                            "_id": None,
                            "avg_ms": {"$avg": "$duration_ms"},
                            "count": {"$sum": 1},
                        }
                    },
                ],
                # --- Browser / OS (for rollup) ---
                "browsers": [
                    {"$match": {"client_info.browser": {"$ne": None}}},
                    {
                        "$group": {
                            "_id": "$client_info.browser",
                            "count": {"$sum": 1},
                        }
                    },
                    {"$sort": {"count": -1}},
                    {"$limit": 15},
                ],
                "operating_systems": [
                    {"$match": {"client_info.os": {"$ne": None}}},
                    {
                        "$group": {
                            "_id": "$client_info.os",
                            "count": {"$sum": 1},
                        }
                    },
                    {"$sort": {"count": -1}},
                    {"$limit": 10},
                ],
                # --- Error breakdown (for rollup) ---
                "error_breakdown": [
                    {"$match": {"type": "error", "metadata.status_code": {"$ne": None}}},
                    {
                        "$group": {
                            "_id": "$metadata.status_code",
                            "count": {"$sum": 1},
                        }
                    },
                ],
                # --- PDB sources (for rollup) ---
                "pdb_sources": [
                    {"$match": {"type": "pdb_upload"}},
                    {
                        "$group": {
                            "_id": "$metadata.source",
                            "count": {"$sum": 1},
                        }
                    },
                ],
                # --- Secondary structure (for rollup) ---
                "secondary_structure": [
                    {"$match": {"type": "secondary_structure"}},
                    {
                        "$group": {
                            "_id": "$metadata.action",
                            "count": {"$sum": 1},
                            "avg_seq_length": {"$avg": "$metadata.seq_length"},
                        }
                    },
                ],
            }
        },
    ]

    agg_result = list(events_coll.aggregate(pipeline))
    facets = agg_result[0] if agg_result else {}

    # --- Build event_counts ---
    event_counts: dict[str, int] = {}
    total_events = 0
    for row in facets.get("totals", []):
        event_counts[row["_id"]] = row["count"]
        total_events += row["count"]

    # --- Uniques ---
    uniques = facets.get("uniques", [{}])
    uniques_row = uniques[0] if uniques else {}
    unique_sessions = len([s for s in uniques_row.get("unique_sessions", []) if s])
    unique_ips = len([i for i in uniques_row.get("unique_ips", []) if i])

    # --- Countries (unique visitors, not event counts) ---
    countries: dict[str, int] = {}
    for row in facets.get("countries", []):
        countries[row["_id"]] = row["visitors"]

    # --- Paths ---
    top_paths: dict[str, int] = {}
    for row in facets.get("paths", []):
        top_paths[row["_id"]] = row["count"]

    # --- Conformer stats ---
    conf_row = (facets.get("conformer_stats") or [{}])[0] if facets.get("conformer_stats") else {}
    conformer_completed = conf_row.get("total", 0)
    conformer_success_count = conf_row.get("success", 0)
    avg_conformer_duration_s = conf_row.get("avg_duration")
    min_conformer_duration_s = conf_row.get("min_duration")
    max_conformer_duration_s = conf_row.get("max_duration")
    avg_peptide_length = conf_row.get("avg_peptide_length")

    # --- Conformer constraint types ---
    conformer_constraint_types: dict[str, int] = {}
    for row in facets.get("conformer_constraints", []):
        ct = row["_id"] or "none"
        conformer_constraint_types[ct] = row["count"]

    # --- Timing ---
    timing_row = (facets.get("timing") or [{}])[0] if facets.get("timing") else {}
    avg_request_ms = timing_row.get("avg_ms")

    # --- Browser / OS ---
    browsers: dict[str, int] = {}
    for row in facets.get("browsers", []):
        if row["_id"]:
            browsers[row["_id"]] = row["count"]
    operating_systems: dict[str, int] = {}
    for row in facets.get("operating_systems", []):
        if row["_id"]:
            operating_systems[row["_id"]] = row["count"]

    # --- Error breakdown ---
    error_by_status: dict[str, int] = {}
    for row in facets.get("error_breakdown", []):
        error_by_status[str(row["_id"])] = row["count"]

    # --- PDB sources ---
    pdb_sources: dict[str, int] = {}
    for row in facets.get("pdb_sources", []):
        if row["_id"]:
            pdb_sources[row["_id"]] = row["count"]

    # --- Secondary structure ---
    ss_data: dict[str, dict[str, Any]] = {}
    for row in facets.get("secondary_structure", []):
        action = row["_id"] or "unknown"
        ss_data[action] = {
            "count": row["count"],
            "avg_seq_length": round(row["avg_seq_length"], 1) if row.get("avg_seq_length") else None,
        }

    # --- Verified emails (query owner_ids collection) ---
    unique_verified_emails = _count_verified_emails_for_period(
        db, period_start, period_end
    )

    # --- Build rollup document ---
    rollup_doc = {
        "period": period_str,
        "period_start": period_start,
        "period_end": period_end,
        "total_events": total_events,
        "event_counts": event_counts,
        "unique_sessions": unique_sessions,
        "unique_ips": unique_ips,
        "unique_verified_emails": unique_verified_emails,
        "countries": countries,
        "top_paths": top_paths,
        "conformer_completed": conformer_completed,
        "conformer_success_count": conformer_success_count,
        "min_conformer_duration_s": min_conformer_duration_s,
        "avg_conformer_duration_s": avg_conformer_duration_s,
        "max_conformer_duration_s": max_conformer_duration_s,
        "avg_peptide_length": avg_peptide_length,
        "conformer_constraint_types": conformer_constraint_types,
        "request_timing": {"avg_ms": avg_request_ms} if avg_request_ms else None,
        "browsers": browsers,
        "operating_systems": operating_systems,
        "error_by_status": error_by_status,
        "pdb_sources": pdb_sources,
        "secondary_structure": ss_data,
        "computed_at": now,
    }

    # Upsert by period (idempotent)
    rollups_coll.update_one(
        {"period": period_str},
        {"$set": rollup_doc},
        upsert=True,
    )

    logger.info(
        "Monthly rollup for %s: %d events, %d sessions, %d IPs, %d countries",
        period_str,
        total_events,
        unique_sessions,
        unique_ips,
        len(countries),
    )

    return rollup_doc


def _count_verified_emails_for_period(
    db: Any,
    period_start: datetime,
    period_end: datetime,
) -> int:
    """Count distinct verified emails that were active during the period.

    "Active" = session was seen (last_seen_at) within the period and has
    email_verified == True.
    """
    from app.services.owners_service import OWNER_IDS_COLLECTION

    coll = db[OWNER_IDS_COLLECTION]
    try:
        result = coll.distinct(
            "email",
            {
                "email_verified": True,
                "email": {"$ne": None},
                "last_seen_at": {"$gte": period_start, "$lt": period_end},
            },
        )
        return len(result)
    except Exception as exc:
        logger.warning("Could not count verified emails: %s", exc)
        return 0

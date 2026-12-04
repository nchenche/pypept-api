from __future__ import annotations

import time
import traceback
from datetime import datetime, timezone
from typing import Any

from celery.exceptions import SoftTimeLimitExceeded
from pypeptdb.log import get_logger

from app.config import Config
from app.lib.embedding.failures import EmbedLog
from app.services import pypept_service
from app.services import analytics_service
from app.services.conformer_jobs_service import MongoEmbedLogSink, update_job
from app.tasks.celery_app import celery_app

logger = get_logger(__name__)


@celery_app.task(bind=True, name="pypept.conformer.generate")
def generate_conformer_task(self, job_id: str, payload: dict[str, Any]) -> None:
    """Run conformer generation and persist status + result in MongoDB."""

    db_name = payload.get("db_name") or "pepedit"
    owner_id = payload.get("owner_id")

    biln = payload.get("biln")
    constraints = payload.get("ss_constraints")
    embed_params = payload.get("embed_params")

    no_hydrogens = bool(payload.get("no_hydrogens", True))
    ph_value = float(payload.get("ph_value", 7.4))
    is_protonated = bool(payload.get("is_protonated", True))

    _t_start = time.monotonic()

    # record task id early
    update_job(
        job_id=job_id,
        db_name=db_name,
        celery_task_id=self.request.id,
        state="running",
        started_at=datetime.now(timezone.utc),
        progress={"stage": "start", "message": "Starting"},
    )

    last_update_at = 0.0

    def progress_cb(evt: dict[str, Any]) -> None:
        nonlocal last_update_at
        now = time.monotonic()
        # throttle writes to mongo
        # if now - last_update_at < 0.1:
        #     return
        last_update_at = now

        stage = evt.get("stage")
        message = evt.get("message")

        print("***************************", flush=True)
        logger.info("Conformer job %s progress: %s", job_id, evt)

        if stage == "embedding" and isinstance(evt.get("current"), int) and isinstance(evt.get("total"), int):
            msg_parts = ["Embedding", f"{evt['current']}/{evt['total']}"]
            if evt.get("mapping_ratio") is not None:
                msg_parts.append(f"ratio={evt['mapping_ratio']}")
            if evt.get("seed") is not None:
                msg_parts.append(f"seed={evt['seed']}")
            message = " (".join([msg_parts[0], ", ".join(msg_parts[1:])]) + ")"

        update_job(
            job_id=job_id,
            db_name=db_name,
            progress={
                "stage": stage,
                "message": message,
                "raw": evt,
            },
        )

    embed_log = _new_embed_log(job_id, db_name)
    report: dict[str, Any] = {}
    try:
        result, rd_mol = pypept_service.generate_conformer(
            biln=biln,
            constraints=constraints,
            no_hydrogens=no_hydrogens,
            is_protonated=is_protonated,
            ph_value=ph_value,
            db_name=db_name,
            owner_id=owner_id,
            embed_params=embed_params,
            embedding_options=payload.get("embedding_options"),
            mapping_ratios=payload.get("mapping_ratios"),
            num_confs=payload.get("num_confs"),
            progress_callback=progress_cb,
            embed_log=embed_log,
            report=report,
        )

        if not result or rd_mol is None:
            update_job(
                job_id=job_id,
                db_name=db_name,
                state="failed",
                finished_at=datetime.now(timezone.utc),
                error={"type": "ConformerGenerationError", "message": "Embedding failed"},
                progress={"stage": "failed", "message": "Embedding failed"},
                embedding_options=_used_options(embed_log),
                embed_log_summary=_finish_embed_log(embed_log, "failed"),
            )
            _record_conformer_completed(db_name, owner_id, biln, _t_start, "failed",
                                        constraint_type="ss_constraints" if constraints else "none")
            return

        props = pypept_service.get_molecular_properties(rd_mol)
        result_ref: dict[str, Any] = {"properties": props}
        if report.get("ss_quality"):
            result_ref["ss_quality"] = report["ss_quality"]
        if report.get("warnings"):
            result_ref["warnings"] = report["warnings"]
        update_job(
            job_id=job_id,
            db_name=db_name,
            state="success",
            finished_at=datetime.now(timezone.utc),
            result_ref=result_ref,
            progress={"stage": "success", "message": "Done"},
            embedding_options=_used_options(embed_log),
            embed_log_summary=_finish_embed_log(embed_log, "success"),
        )
        _record_conformer_completed(db_name, owner_id, biln, _t_start, "success",
                                    constraint_type="ss_constraints" if constraints else "none")
    except BaseException as exc:
        # BaseException so SIGTERM kills still get captured if possible, but note
        # that terminate=True may hard-kill the process before this runs.
        logger.exception("Conformer job %s failed", job_id)
        tb = traceback.format_exc()
        update_job(
            job_id=job_id,
            db_name=db_name,
            state="failed",
            finished_at=datetime.now(timezone.utc),
            error={
                "type": type(exc).__name__,
                "message": str(exc),
                "traceback": tb[-8000:],
            },
            progress={"stage": "failed", "message": "Unhandled exception"},
            embedding_options=_used_options(embed_log),
            embed_log_summary=_finish_embed_log(
                embed_log, "timeout" if isinstance(exc, SoftTimeLimitExceeded) else "error"
            ),
        )
        _record_conformer_completed(db_name, owner_id, biln, _t_start, "failed",
                                    constraint_type="ss_constraints" if constraints else "none")
        raise


@celery_app.task(bind=True, name="pypept.conformer.generate_from_template")
def generate_conformer_from_template_task(self, job_id: str, payload: dict[str, Any]) -> None:
    """Run conformer-from-template generation and persist status + result in MongoDB."""

    db_name = payload.get("db_name") or "pepedit"
    owner_id = payload.get("owner_id")

    biln = payload.get("biln")
    template_id = payload.get("template_id")
    scaffold_mappings = payload.get("scaffold_mappings")
    embed_params = payload.get("embed_params")

    no_hydrogens = bool(payload.get("no_hydrogens", True))
    ph_value = float(payload.get("ph_value", 7.4))
    is_protonated = bool(payload.get("is_protonated", True))

    _t_start = time.monotonic()

    update_job(
        job_id=job_id,
        db_name=db_name,
        state="running",
        progress={"stage": "starting", "message": "Starting conformer-from-template generation"},
    )

    last_update_at = 0.0

    def progress_cb(evt: dict[str, Any]) -> None:
        nonlocal last_update_at
        now = time.monotonic()
        last_update_at = now

        stage = evt.get("stage")
        message = evt.get("message")

        logger.info("Conformer-from-template job %s progress: %s", job_id, evt)

        if stage == "embedding" and isinstance(evt.get("current"), int) and isinstance(evt.get("total"), int):
            msg_parts = ["Embedding", f"{evt['current']}/{evt['total']}"]
            if evt.get("mapping_ratio") is not None:
                msg_parts.append(f"ratio={evt['mapping_ratio']}")
            if evt.get("seed") is not None:
                msg_parts.append(f"seed={evt['seed']}")
            message = " (".join([msg_parts[0], ", ".join(msg_parts[1:])]) + ")"

        update_job(
            job_id=job_id,
            db_name=db_name,
            progress={
                "stage": stage,
                "message": message,
                "raw": evt,
            },
        )

    embed_log = _new_embed_log(job_id, db_name)
    try:
        report: dict[str, Any] = {}
        success, rd_mol = pypept_service.generate_conformer_from_template(
            biln=biln,
            template_id=template_id,
            scaffold_mappings=scaffold_mappings,
            no_hydrogens=no_hydrogens,
            is_protonated=is_protonated,
            ph_value=ph_value,
            db_name=db_name,
            owner_id=owner_id,
            embed_params=embed_params,
            embedding_options=payload.get("embedding_options"),
            mapping_ratios=payload.get("mapping_ratios"),
            num_confs=payload.get("num_confs"),
            progress_callback=progress_cb,
            report=report,
            embed_log=embed_log,
        )

        if not success or rd_mol is None:
            update_job(
                job_id=job_id,
                db_name=db_name,
                state="failed",
                finished_at=datetime.now(timezone.utc),
                error={
                    "type": "ConformerFromTemplateError",
                    "message": "Conformer generation from template failed",
                },
                progress={"stage": "failed", "message": "Failed"},
                embedding_options=_used_options(embed_log),
                embed_log_summary=_finish_embed_log(embed_log, "failed"),
            )
            _record_conformer_completed(db_name, owner_id, biln, _t_start, "failed",
                                        constraint_type="template")
            return

        props = pypept_service.get_molecular_properties(rd_mol)

        result_ref: dict[str, Any] = {"properties": props}
        if report.get("template_warnings"):
            result_ref["template_warnings"] = report["template_warnings"]
        if report.get("pipeline_mode"):
            result_ref["pipeline_mode"] = report["pipeline_mode"]
        if report.get("local_rebuild"):
            result_ref["local_rebuild"] = report["local_rebuild"]
        if report.get("validation"):
            result_ref["validation"] = report["validation"]
        if report.get("warnings"):
            result_ref["warnings"] = report["warnings"]
        if report.get("template_fit"):
            result_ref["template_fit"] = report["template_fit"]

        update_job(
            job_id=job_id,
            db_name=db_name,
            state="success",
            finished_at=datetime.now(timezone.utc),
            result_ref=result_ref,
            progress={"stage": "success", "message": "Done"},
            embedding_options=_used_options(embed_log),
            embed_log_summary=_finish_embed_log(embed_log, "success"),
        )
        _record_conformer_completed(db_name, owner_id, biln, _t_start, "success",
                                    constraint_type="template")
    except BaseException as exc:
        logger.exception("Conformer-from-template job %s failed", job_id)
        tb = traceback.format_exc()
        update_job(
            job_id=job_id,
            db_name=db_name,
            state="failed",
            finished_at=datetime.now(timezone.utc),
            error={
                "type": type(exc).__name__,
                "message": str(exc),
                "traceback": tb[-8000:],
            },
            progress={"stage": "failed", "message": "Unhandled exception"},
            embedding_options=_used_options(embed_log),
            embed_log_summary=_finish_embed_log(
                embed_log, "timeout" if isinstance(exc, SoftTimeLimitExceeded) else "error"
            ),
        )
        _record_conformer_completed(db_name, owner_id, biln, _t_start, "failed",
                                    constraint_type="template")
        raise


# ---------------------------------------------------------------------------
# Embedding log helpers (shared by both conformer task variants)
# ---------------------------------------------------------------------------


def _new_embed_log(job_id: str, db_name: str) -> EmbedLog:
    ttl_days = int(getattr(Config, "CONFORMER_JOBS_TTL_DAYS", 30) or 30)
    return EmbedLog(job_id=job_id, sink=MongoEmbedLogSink(job_id=job_id, db_name=db_name, ttl_days=ttl_days))


def _used_options(embed_log: EmbedLog) -> dict[str, Any] | None:
    """Options actually used by the worker (from the log header), stored with the job."""
    header = embed_log.header or {}
    if not header.get("options"):
        return None
    return {
        "mode": header.get("mode"),
        "options": header.get("options"),
        "fingerprint": header.get("options_fingerprint"),
        "sources": header.get("option_sources"),
    }


def _finish_embed_log(embed_log: EmbedLog, outcome: str) -> dict[str, Any] | None:
    """Flush the log and return its summary for the job document (never raises)."""
    try:
        return embed_log.finish(outcome)
    except Exception:
        logger.debug("Failed to finish the embedding log", exc_info=True)
        return None


# ---------------------------------------------------------------------------
# Analytics helper (shared by both conformer task variants)
# ---------------------------------------------------------------------------


def _record_conformer_completed(
    db_name: str,
    owner_id: str | None,
    biln: str | None,
    t_start: float,
    status: str,
    constraint_type: str = "none",
) -> None:
    """Fire a ``conformer_completed`` analytics event (best-effort).

    *constraint_type* is one of:
    - ``"ss_constraints"`` — secondary-structure-based constraints
    - ``"template"`` — 3D template / scaffold guided
    - ``"none"`` — unconstrained generation
    """
    try:
        duration_s = round(time.monotonic() - t_start, 2)
        biln_length = len(biln.split("-")) if biln else None
        analytics_service.record_event(
            event_type="conformer_completed",
            session_id=owner_id,
            metadata={
                "status": status,
                "duration_s": duration_s,
                "biln_length": biln_length,
                "constraint_type": constraint_type,
            },
            db_name=db_name,
        )
    except Exception:
        # Analytics must never break a conformer job
        logger.debug("Failed to record conformer_completed event", exc_info=True)

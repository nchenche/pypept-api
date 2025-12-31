from __future__ import annotations

import time
import traceback
from datetime import datetime, timezone
from typing import Any

from pypeptdb.log import get_logger

from app.services import pypept_service
from app.services.conformer_jobs_service import update_job
from app.tasks.celery_app import celery_app

logger = get_logger(__name__)


@celery_app.task(bind=True, name="pypept.conformer.generate")
def generate_conformer_task(self, job_id: str, payload: dict[str, Any]) -> None:
    """Run conformer generation and persist status + result in MongoDB."""

    db_name = payload.get("db_name") or "pepedit"
    owner_id = payload.get("owner_id")

    biln = payload.get("biln")
    constraints = payload.get("ss_constraints")
    embed_params = payload.get("embed_params") or {"use_random_coords": True, "timeout": 50}

    no_hydrogens = bool(payload.get("no_hydrogens", True))
    ph_value = float(payload.get("ph_value", 7.4))
    is_protonated = bool(payload.get("is_protonated", True))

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
            progress_callback=progress_cb,
        )

        if not result or rd_mol is None:
            update_job(
                job_id=job_id,
                db_name=db_name,
                state="failed",
                finished_at=datetime.now(timezone.utc),
                error={"type": "ConformerGenerationError", "message": "Embedding failed"},
                progress={"stage": "failed", "message": "Embedding failed"},
            )
            return

        props = rd_mol.GetPropsAsDict() if rd_mol is not None else {}
        update_job(
            job_id=job_id,
            db_name=db_name,
            state="success",
            finished_at=datetime.now(timezone.utc),
            result_ref={"properties": props},
            progress={"stage": "success", "message": "Done"},
        )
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
        )
        raise


@celery_app.task(bind=True, name="pypept.conformer.generate_from_template")
def generate_conformer_from_template_task(self, job_id: str, payload: dict[str, Any]) -> None:
    """Run conformer-from-template generation and persist status + result in MongoDB."""

    db_name = payload.get("db_name") or "pepedit"
    owner_id = payload.get("owner_id")

    biln = payload.get("biln")
    template_id = payload.get("template_id")
    scaffold_mappings = payload.get("scaffold_mappings")
    embed_params = payload.get("embed_params") or {"use_random_coords": True, "timeout": 50}

    no_hydrogens = bool(payload.get("no_hydrogens", True))
    ph_value = float(payload.get("ph_value", 7.4))
    is_protonated = bool(payload.get("is_protonated", True))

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

    try:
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
            progress_callback=progress_cb,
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
            )
            return

        props = rd_mol.GetPropsAsDict() if rd_mol is not None else {}

        update_job(
            job_id=job_id,
            db_name=db_name,
            state="success",
            finished_at=datetime.now(timezone.utc),
            result_ref={"properties": props},
            progress={"stage": "success", "message": "Done"},
        )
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
        )
        raise

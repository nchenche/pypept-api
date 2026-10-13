from pathlib import Path
import json
from flask import Blueprint, jsonify, request
from datetime import datetime, timezone
import uuid

from app.services.conformer_jobs_service import (
    create_job,
    delete_jobs,
    get_job,
    list_jobs,
    serialize_job,
    update_job,
    update_job_metadata,
)
from app.services import owners_service
from app.tasks.celery_app import celery_app

from app.config import Config
from app.services import pypept_service, utils, analytics_service
from app.services.utils import (
    get_session_id_from_request as _get_session_id_from_request,
)
from app.services.utils import get_client_ip

from pypeptdb.log import get_logger

logger = get_logger(__name__)

bp = Blueprint("pypept", __name__)


def _error_response(message, status_code):
    return (
        jsonify(
            {
                "status": "error",
                "message": message,
                "meta": {
                    "timestamp": datetime.now().isoformat() + "Z",
                    "error_code": status_code,
                },
            }
        ),
        status_code,
    )


@bp.route("/status", methods=["GET"])
def status():
    return jsonify({"status": "success", "message": "API is running"}), 200


@bp.route("/conversions/helm-to-biln", methods=["POST"])
def convert_helm_to_biln():
    payload = request.get_json(silent=True) or {}
    sequence = payload.get("sequence")
    db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"
    owner_id = payload.get("owner_id") or request.args.get("owner_id")

    if not sequence:
        return jsonify({"status": "error", "message": "No sequence provided"}), 400

    biln, error = pypept_service.format_to(
        sequence=sequence,
        format_dest="biln",
        db_name=db_name,
        owner_id=owner_id,
    )
    if error:
        return jsonify({"status": "error", "message": error}), 400

    return (
        jsonify(
            {
                "status": "success",
                "data": {"biln": biln},
                "meta": {"timestamp": datetime.utcnow().isoformat() + "Z"},
            }
        ),
        200,
    )


@bp.route("/conversions/biln-to-helm", methods=["POST"])
def convert_biln_to_helm():
    payload = request.get_json(silent=True) or {}
    sequence = payload.get("sequence")
    db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"
    owner_id = payload.get("owner_id") or request.args.get("owner_id")

    if not sequence:
        return jsonify({"status": "error", "message": "No sequence provided"}), 400

    helm, error = pypept_service.format_to(
        sequence=sequence,
        format_dest="helm",
        db_name=db_name,
        owner_id=owner_id,
    )
    if error:
        return jsonify({"status": "error", "message": error}), 400

    return (
        jsonify(
            {
                "status": "success",
                "data": {"helm": helm},
                "meta": {"timestamp": datetime.utcnow().isoformat() + "Z"},
            }
        ),
        200,
    )


@bp.route("/conversions/smiles-to-biln", methods=["POST"])
def convert_biln_to_smiles():
    # Assuming the sequence is sent in the JSON body of the request
    data = request.get_json()
    sequence = data.get("sequence", None)
    db_name = data.get("db_name") or request.args.get("db_name") or "pepedit"
    owner_id = data.get("owner_id") or request.args.get("owner_id")

    if sequence is None:
        return jsonify({"error": "No sequence provided"}), 400

    # convert to smiles
    conversion, error = pypept_service.format_to(
        sequence=sequence,
        format_dest="smiles",
        db_name=db_name,
        owner_id=owner_id,
    )

    result = {"data": conversion, "error": error}

    return jsonify(result)


@bp.route("/pdb_from_seq", methods=["POST"])
def get_pdb_from_sequence():
    # Assuming the sequence is sent in the JSON body of the request
    data = request.get_json()
    sequence = data.get("sequence")
    db_name = data.get("db_name") or request.args.get("db_name") or "pepedit"
    owner_id = data.get("owner_id") or request.args.get("owner_id")

    if sequence is None:
        return jsonify({"error": "No sequence provided"}), 400

    # get pdb as a string
    pdb_string, error = pypept_service.get_pdb(
        biln_sequence=sequence,
        db_name=db_name,
        owner_id=owner_id,
    )

    result = {"data": pdb_string, "error": error}

    return jsonify(result)


@bp.route("/predict_secondary_structure", methods=["POST"])
def predict_secondary_structure():
    # Assuming the sequence is sent in the JSON body of the request
    data = request.get_json()
    sequence = data.get("sequence")

    if sequence is None:
        return jsonify({"error": "No sequence provided"}), 400

    # predict secondary structure
    secondary_structure = None
    error = None
    try:
        secondary_structure, error = pypept_service.predict_secondary_structure(
            sequence=sequence
        )
    except Exception as exc:
        logger.exception("predict_secondary_structure failed")
        error = str(exc)

    result = {"data": secondary_structure, "error": error}

    # Track secondary structure prediction (always, regardless of error)
    try:
        analytics_service.record_event(
            event_type="secondary_structure",
            ip=get_client_ip(),
            metadata={
                "action": "predict",
                "seq_length": len(sequence) if sequence else 0,
                "status": "error" if error else "success",
            },
        )
    except Exception:
        pass

    return jsonify(result)


@bp.route("/generate_secondary_structure", methods=["POST"])
def generate_secondary_structure():
    # Assuming the sequence is sent in the JSON body of the request
    data = request.get_json()
    # print(data)
    sequence = data.get("sequence", None)
    seq_structure = data.get("ss_value", None)

    if not sequence:
        return jsonify({"error": "No sequence provided"}), 400
    if not seq_structure:
        logger.info("No secondary structure (ss_value) provided...")
        # predict secondary structure
        try:
            seq_structure, error = pypept_service.predict_secondary_structure(
                sequence=sequence
            )
        except:
            logger.info("Error in predicting the secondary structure...")
            return (
                jsonify(
                    {data: "", error: "Error in predicting the secondary structure..."}
                ),
                400,
            )

    # predict secondary structure
    pdb_string, error = pypept_service.generate_secondary_structure(
        sequence=sequence, sec_struct=seq_structure
    )

    result = {"data": pdb_string, "error": error}

    # Track secondary structure generation (always, regardless of error)
    try:
        ss_comp = {}
        if seq_structure:
            ss_comp = {
                "helix": seq_structure.count("H"),
                "sheet": seq_structure.count("E"),
                "coil": seq_structure.count("-") + seq_structure.count("C"),
            }
        analytics_service.record_event(
            event_type="secondary_structure",
            ip=get_client_ip(),
            metadata={
                "action": "generate",
                "seq_length": len(sequence) if sequence else 0,
                "ss_composition": ss_comp,
                "status": "error" if error else "success",
            },
        )
    except Exception:
        pass

    return jsonify(result)


from pymongo.errors import PyMongoError


@bp.route("/molecules/depiction/2d", methods=["GET"])
def generate_peptide_2d_depiction():
    try:
        # Extract query parameters
        sequence = request.args.get("sequence", None)
        mode = request.args.get("mode", "local")
        mode = mode.lower() if mode in ("local", "rdkit") else "local"
        svg_structure = request.args.get("svg-structure", "modified")
        svg_structure = (
            svg_structure.lower()
            if svg_structure in ("modified", "original")
            else "modified"
        )
        width = int(request.args.get("width", 800))
        height = int(request.args.get("height", 800))
        is_atom_indices = request.args.get("show-atom-indices", "false")
        is_atom_indices = is_atom_indices.lower() == "true"
        is_protonated = request.args.get("is_protonated", "false")
        is_protonated = is_protonated.lower() == "true"
        condensed = request.args.get("condensed", "false").lower() == "true"
        ph_value = float(request.args.get("ph_value", 7.4))
        db_name = request.args.get("db_name") or "pepedit"
        owner_id = request.args.get("owner_id")

        logger.info(f"pH value for protonation: {ph_value}")

        if not sequence:
            return jsonify({"error": "No sequence provided"}), 400

        # Compute 2d depiction
        svg, molecule, mol_with_props= pypept_service.generate_2d_depiction(
            sequence=sequence,
            mode=mode,
            svg_structure=svg_structure,
            width=width,
            height=height,
            is_atom_indices=is_atom_indices,
            is_protonated=is_protonated,
            ph_value=ph_value,
            db_name=db_name,
            owner_id=owner_id,
            condensed=condensed,
        )

        props = pypept_service.get_molecular_properties(mol_with_props) if mol_with_props is not None else {}
        smiles = props.get("SMILES", None)
        helm = props.get("HELM", None)
        inchi = props.get("InChI", None)
        inchikey = props.get("InChIKey", None)
        sdf_2d = props.get("SDF2", None)


        # Build response
        response = {
            "status": "success",
            "data": {
                "svg": svg,
                "monomers": molecule.monomers,
                "smiles": smiles,
                "helm": helm,
                "sdf": sdf_2d,
                "inchi": inchi,
                "inchikey": inchikey,
            },
            "meta": {"timestamp": datetime.now().isoformat() + "Z"},
        }
        return jsonify(response), 200
    except PyMongoError as ce:
        return (
            jsonify(
                {
                    "status": "error",
                    "message": f"Database connection error: {str(ce)}",
                    "meta": {
                        "timestamp": datetime.now().isoformat() + "Z",
                        "error_code": 500,
                    },
                }
            ),
            500,
        )
    except ValueError as e:
        return (
            jsonify(
                {
                    "status": "error",
                    "message": f"Invalid query parameter values: {str(e)} ",
                    "meta": {
                        "timestamp": datetime.now().isoformat() + "Z",
                        "error_code": 400,
                    },
                }
            ),
            400,
        )
    except Exception as e:
        return (
            jsonify(
                {
                    "status": "error",
                    "message": f"An unexpected error occurred: {str(e)}",
                    "meta": {
                        "timestamp": datetime.now().isoformat() + "Z",
                        "error_code": 500,
                    },
                }
            ),
            500,
        )


@bp.route("/molecules/generate_3d", methods=["POST"])
def generate_3d():
    try:
        data = request.get_json()
        sequence = data.get("sequence")
        secstruct = data.get("secstruct", None)
        db_name = data.get("db_name") or request.args.get("db_name") or "pepedit"
        owner_id = data.get("owner_id") or request.args.get("owner_id")

        query_params = request.args
        # Extract query parameters
        without_ss = query_params.get("without_ss", "true")
        without_ss = without_ss.lower() == "true"
        no_hydrogens = query_params.get("no_hydrogens", "true")
        no_hydrogens = no_hydrogens.lower() == "true"
        is_protonated = query_params.get("is_protonated", "false")
        is_protonated = is_protonated.lower() == "true"
        ph_value = float(query_params.get("ph_value", 7.4))

        if not sequence:
            return _error_response("No sequence provided", 400)

        # Generate output path
        basename = f"{datetime.now().strftime('%Y%m%d_%H%M%S')}_{uuid.uuid4().hex[:6]}"
        basename = "tmp_structure"
        output_path = Config.UPLOAD_FOLDER / f"{basename}"
        pdb_path = output_path.with_suffix(".pdb")
        sdf_path = output_path.with_suffix(".sdf")
        smiles_path = output_path.with_suffix(".smi")
        zip_output_path = Config.EXPORT_FOLDER / f"bundle_{basename}.zip"
        pdf_path = None

        # Generate and write the PDB file, SMILES, and SDF strings
        logger.info(f"Generating 3D structure for sequence: {sequence}")
        pdb_string, smiles, sdf_string = pypept_service.generate_pdb(
            biln_sequence=sequence,
            without_ss=without_ss,
            secstruct=secstruct,
            outname=str(output_path.absolute()),
            no_hydrogens=no_hydrogens,
            is_protonated=is_protonated,
            ph_value=ph_value,
            db_name=db_name,
            owner_id=owner_id,
        )

        # Generate an archive for the output files
        utils.create_zip_bundle(
            pdb_path=pdb_path,
            sdf_path=sdf_path,
            smiles_path=smiles_path,
            zip_output_path=zip_output_path,
            pdf_path=None,  # or set if you generate it later
        )

        response = {
            "status": "success",
            "data": {
                "pdb": pdb_string,
                "smiles": smiles,
                "sdf": sdf_string,
                "biln": sequence,
                "pdb_download_url": f"/download/uploads/{pdb_path.name}",
                "zip_download_url": f"/download/exports/{zip_output_path.name}",
                "pdf_download_url": (
                    f"/download/uploads/{pdf_path.name}" if pdf_path else None
                ),
            },
            "meta": {
                "timestamp": datetime.now().isoformat() + "Z",
                "inputs": data,
                "query_params": query_params.to_dict(),
            },
        }
        return jsonify(response), 200

    except ValueError as ve:
        return _error_response(str(ve), 400)

    except Exception as e:
        logger.exception("Unhandled exception during 3D generation")
        return _error_response(f"An unexpected error occurred: {str(e)}", 500)


@bp.route("/molecules/generate_conformer", methods=["POST"])
def generate_conformer():
    """Async entrypoint: enqueue conformer generation and return a job_id.

    This endpoint creates a conformer-generation job record, enqueues a Celery task,
    and immediately returns a 202 response with URLs to poll job status or cancel.

    Expects JSON body:
      - biln (str, required): BILN sequence to build/optimize a 3D conformer for
      - db_name (str, optional): Mongo database name (default: "pepedit")
      - owner_id (str, optional): owner/user scope for monomer lookup
      - embed_params (dict, optional): RDKit embedding params forwarded to the worker
        (default: {"use_random_coords": True, "timeout": 50})

    Query parameters:
      - no_hydrogens (bool, optional): omit hydrogens in output (default: true)
      - ph_value (float, optional): pH used for protonation state (default: 7.4)
      - is_protonated (bool, optional): protonate before embedding (default: true)

    Session handling:
      - session_id can be provided via JSON body, query param, or X-Session-Id header
      - If not provided, a new session is created automatically
      - The session_id is returned in the response and required for status/cancel

    Returns:
      - 202 Accepted with:
        - session_id
        - job_id
        - status_url: /api/core/molecules/conformer_jobs/<job_id>?session_id=...
        - cancel_url: /api/core/molecules/conformer_jobs/<job_id>/cancel?session_id=...
        - session_jobs_url: /api/db/sessions/<session_id>/conformer_jobs
    """
    payload = request.get_json(silent=True) or {}
    biln = payload.get("biln")
    if not biln:
        return _error_response("Missing 'biln'", 400)

    db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"
    owner_id = payload.get("owner_id") or request.args.get("owner_id")
    embed_params = payload.get(
        "embed_params", {"use_random_coords": True, "timeout": 50}
    )

    # Session handling: use provided session_id or create a new one
    session_id = _get_session_id_from_request(payload)
    if not session_id:
        # Auto-generate a new session for this job
        session_id = owners_service.generate_owner_id()
        try:
            owners_service.create_owner_id(
                owner_id=session_id, db_name=db_name, user_id=None
            )
        except Exception:
            # Session creation failed, but continue (job won't be scoped)
            logger.warning(
                f"Failed to create session {session_id}, job will be sessionless"
            )
            session_id = None
    else:
        # Touch existing session to extend TTL
        try:
            owners_service.get_owner_id(
                owner_id=session_id, db_name=db_name, touch=True
            )
        except Exception:
            pass

    # Convenience: if a session_id is present but owner_id isn't, default owner_id
    # to the session_id so monomer lookup uses the personal/session scope.
    if not owner_id and session_id:
        owner_id = session_id

    query_params = request.args
    no_hydrogens = query_params.get("no_hydrogens", "true").lower() == "true"
    ph_value = query_params.get("ph_value", default=7.4, type=float)
    is_protonated = query_params.get("is_protonated", default="true").lower() == "true"

    job_id = str(uuid.uuid4())
    task_payload = dict(payload)
    task_payload.update(
        {
            "db_name": db_name,
            "owner_id": owner_id,
            "session_id": session_id,
            "embed_params": embed_params,
            "no_hydrogens": no_hydrogens,
            "ph_value": ph_value,
            "is_protonated": is_protonated,
        }
    )

    try:
        ttl_days = int(getattr(Config, "CONFORMER_JOBS_TTL_DAYS", 30))
    except Exception:
        ttl_days = 30

    try:
        # Create a new conformer job entry in the database 'mongoDB'
        create_job(
            job_id=job_id,
            db_name=db_name,
            owner_id=owner_id,
            session_id=session_id,
            ttl_days=ttl_days,
            inputs={"payload": task_payload, "query_params": query_params.to_dict()},
        )
    except Exception as exc:
        logger.exception("Failed to create conformer job")
        return _error_response(f"Failed to create job: {exc}", 500)

    try:
        from app.tasks.conformer_tasks import generate_conformer_task

        # Enqueue the conformer generation task asynchronously
        async_result = generate_conformer_task.apply_async(
            args=[job_id, task_payload],
            task_id=job_id,
        )
        # Update the job entry with the Celery task ID
        update_job(
            job_id=job_id,
            db_name=db_name,
            celery_task_id=async_result.id,
        )
    except Exception as exc:
        logger.exception("Failed to enqueue conformer job")
        # Mark the job as failed due to enqueue error
        update_job(
            job_id=job_id,
            db_name=db_name,
            state="failed",
            error={"type": type(exc).__name__, "message": str(exc)},
        )
        return _error_response(f"Failed to enqueue job: {exc}", 503)

    # Build response URLs with session_id for stateful access
    session_param = f"?session_id={session_id}" if session_id else ""
    return (
        jsonify(
            {
                "status": "success",
                "data": {
                    "session_id": session_id,
                    "job_id": job_id,
                    "status_url": f"/api/core/molecules/conformer_jobs/{job_id}{session_param}",
                    "cancel_url": f"/api/core/molecules/conformer_jobs/{job_id}/cancel{session_param}",
                    "session_jobs_url": (
                        f"/api/db/sessions/{session_id}/conformer_jobs"
                        if session_id
                        else None
                    ),
                },
                "meta": {"timestamp": datetime.now().isoformat() + "Z"},
            }
        ),
        202,
    )


@bp.route("/molecules/conformer_jobs", methods=["GET"])
def list_conformer_jobs():
    """List conformer jobs, optionally filtered by session_id, owner_id, or scope.

    Query params:
      - session_id: str (recommended) - filter by session
      - owner_id: str - filter by owner
      - scope: str - filter by scope ("anonymous"|"owner")
      - db_name: str (default: pepedit)
      - limit: int (default: 50, max: 200)
      - before: ISO datetime for pagination
    """
    db_name = request.args.get("db_name") or "pepedit"
    session_id = _get_session_id_from_request()
    owner_id = request.args.get("owner_id")
    scope = request.args.get("scope")
    limit = request.args.get("limit", default=50, type=int)
    before_raw = request.args.get("before")

    before_dt = None
    if before_raw:
        try:
            # Accept either plain ISO or a trailing 'Z'.
            before_dt = datetime.fromisoformat(before_raw.replace("Z", "+00:00"))
        except Exception:
            return _error_response("Invalid 'before' (expected ISO datetime)", 400)

    try:
        docs = list_jobs(
            db_name=db_name,
            session_id=session_id,
            owner_id=owner_id,
            scope=scope,
            limit=limit,
            before=before_dt,
        )
    except Exception as exc:
        logger.exception("Failed to list jobs")
        return _error_response(f"Failed to list jobs: {exc}", 500)

    items = [serialize_job(d) for d in docs]
    next_before = items[-1]["created_at"] if items else None

    return (
        jsonify(
            {
                "status": "success",
                "data": {"items": items, "next": {"before": next_before}},
                "meta": {"timestamp": datetime.now().isoformat() + "Z"},
            }
        ),
        200,
    )


@bp.route("/molecules/conformer_jobs/<job_id>", methods=["GET"])
def get_conformer_job(job_id: str):
    """Get a conformer job by ID.

    Requires session_id if the job was created with one.

    Query params:
      - session_id: str (via query, header X-Session-Id)
      - db_name: str (default: pepedit)
    """
    db_name = request.args.get("db_name") or "pepedit"
    session_id = _get_session_id_from_request()

    try:
        doc = get_job(job_id=job_id, db_name=db_name)
    except Exception as exc:
        logger.exception("Failed to fetch job")
        return _error_response(f"Failed to fetch job: {exc}", 500)

    if not doc:
        return _error_response("Job not found", 404)

    # Enforce session ownership if job has a session_id
    job_session_id = doc.get("session_id")
    if job_session_id and job_session_id != session_id:
        # Don't leak that the job exists
        return _error_response("Job not found", 404)

    return (
        jsonify(
            {
                "status": "success",
                "data": serialize_job(doc),
                "meta": {"timestamp": datetime.now().isoformat() + "Z"},
            }
        ),
        200,
    )


@bp.route("/molecules/conformer_jobs/<job_id>/cancel", methods=["POST"])
def cancel_conformer_job(job_id: str):
    """Cancel a conformer job.

    Requires session_id if the job was created with one.

    Query params:
      - session_id: str (via query, header X-Session-Id)
      - db_name: str (default: pepedit)
    """
    db_name = request.args.get("db_name") or "pepedit"
    session_id = _get_session_id_from_request()

    doc = get_job(job_id=job_id, db_name=db_name)
    if not doc:
        return _error_response("Job not found", 404)

    # Enforce session ownership if job has a session_id
    job_session_id = doc.get("session_id")
    if job_session_id and job_session_id != session_id:
        return _error_response("Job not found", 404)

    state = doc.get("state")
    if state in {"success", "failed", "canceled"}:
        return _error_response(f"Job already finished (state={state})", 409)

    celery_task_id = doc.get("celery_task_id") or job_id

    # Mark canceled in Mongo first (the worker may be killed immediately).
    update_job(
        job_id=job_id,
        db_name=db_name,
        cancel_requested=True,
        state="canceled",
        finished_at=datetime.now(timezone.utc),
        progress={"stage": "canceled", "message": "Canceled by user"},
    )

    try:
        celery_app.control.revoke(celery_task_id, terminate=True, signal="SIGTERM")
    except Exception:
        logger.exception("Failed to revoke celery task")
        # Do not fail the API request: state is already set to canceled.

    return (
        jsonify(
            {
                "status": "success",
                "data": {"job_id": job_id, "state": "canceled"},
                "meta": {"timestamp": datetime.now().isoformat() + "Z"},
            }
        ),
        200,
    )


@bp.route("/molecules/conformer_jobs/<job_id>", methods=["DELETE"])
def delete_conformer_job(job_id: str):
    """Delete a single conformer job.

    Requires session_id if the job was created with one.

    Query params:
      - session_id: str (via query, header X-Session-Id)
      - db_name: str (default: pepedit)
    """
    db_name = request.args.get("db_name") or "pepedit"
    session_id = _get_session_id_from_request()

    try:
        result = delete_jobs(
            job_ids=[job_id],
            db_name=db_name,
            session_id=session_id,
        )
    except Exception as exc:
        logger.exception("Failed to delete job")
        return _error_response(f"Failed to delete job: {exc}", 500)

    if job_id in result["not_found"]:
        return _error_response("Job not found", 404)

    if result["errors"].get(job_id):
        return _error_response(f"Failed to delete job: {result['errors'][job_id]}", 500)

    return (
        jsonify(
            {
                "status": "success",
                "data": {"job_id": job_id, "deleted": True},
                "meta": {"timestamp": datetime.now().isoformat() + "Z"},
            }
        ),
        200,
    )


@bp.route("/molecules/conformer_jobs", methods=["DELETE"])
def delete_conformer_jobs_bulk():
    """Delete one or more conformer jobs.

    Requires session_id if the jobs were created with one.

    Query params:
      - session_id: str (via query, header X-Session-Id)
      - db_name: str (default: pepedit)

    Body (JSON):
      - job_ids: list[str]  (required, max 100)
    """
    db_name = request.args.get("db_name") or "pepedit"
    session_id = _get_session_id_from_request()
    payload = request.get_json(silent=True) or {}

    job_ids = payload.get("job_ids")
    if not job_ids or not isinstance(job_ids, list):
        return _error_response("'job_ids' must be a non-empty list of strings", 400)

    if len(job_ids) > 100:
        return _error_response("Cannot delete more than 100 jobs at once", 400)

    # Validate that all entries are strings.
    if not all(isinstance(jid, str) and jid.strip() for jid in job_ids):
        return _error_response(
            "All entries in 'job_ids' must be non-empty strings", 400
        )

    try:
        result = delete_jobs(
            job_ids=job_ids,
            db_name=db_name,
            session_id=session_id,
        )
    except Exception as exc:
        logger.exception("Failed to delete jobs")
        return _error_response(f"Failed to delete jobs: {exc}", 500)

    return (
        jsonify(
            {
                "status": "success",
                "data": {
                    "deleted": result["deleted"],
                    "not_found": result["not_found"],
                    "errors": result["errors"],
                },
                "meta": {"timestamp": datetime.now().isoformat() + "Z"},
            }
        ),
        200,
    )


@bp.route("/molecules/conformer_jobs/<job_id>", methods=["PATCH"])
def update_conformer_job(job_id: str):
    """Update a conformer job's metadata (name and/or description).

    Requires session_id if the job was created with one.

    Query params:
      - session_id: str (via query, header X-Session-Id)
      - db_name: str (default: pepedit)

    Body (JSON):
      - name: str | null (max 200 chars; empty string treated as null)
      - description: str | null (max 2000 chars; empty string treated as null)
    """
    db_name = request.args.get("db_name") or "pepedit"
    session_id = _get_session_id_from_request()
    payload = request.get_json(silent=True) or {}

    # Fetch job to check existence and session ownership
    doc = get_job(job_id=job_id, db_name=db_name)
    if not doc:
        return _error_response("Job not found", 404)

    # Enforce session ownership if job has a session_id
    job_session_id = doc.get("session_id")
    if job_session_id and job_session_id != session_id:
        return _error_response("Job not found", 404)

    # Check for updatable fields
    has_name = "name" in payload
    has_description = "description" in payload
    if not has_name and not has_description:
        return _error_response(
            "No updatable fields provided (expected: 'name' and/or 'description')", 400
        )

    # Validate types
    name = payload.get("name", ...)
    description = payload.get("description", ...)

    if has_name and name is not None and not isinstance(name, str):
        return _error_response("'name' must be a string or null", 400)
    if has_description and description is not None and not isinstance(description, str):
        return _error_response("'description' must be a string or null", 400)

    try:
        updated_doc = update_job_metadata(
            job_id=job_id,
            db_name=db_name,
            name=name if has_name else ...,
            description=description if has_description else ...,
        )
    except Exception as exc:
        logger.exception("Failed to update job metadata")
        return _error_response(f"Failed to update job: {exc}", 500)

    if not updated_doc:
        return _error_response("Job not found", 404)

    return (
        jsonify(
            {
                "status": "success",
                "data": serialize_job(updated_doc),
                "meta": {"timestamp": datetime.now().isoformat() + "Z"},
            }
        ),
        200,
    )


@bp.route("/molecules/template_mapping_report", methods=["POST"])
def template_mapping_report():
    """Dry run of a template mapping (no embedding).

    Returns, per mapped designed chain, the status of every template position
    (constrained, partial, unresolved, masked...) with issues such as rejected
    backbone atoms, chirality mismatches or backbone breaks between bonded
    designed residues. Same body as ``/molecules/generate_3d_from_template``.

    HTTPIE example:
        http POST :5000/api/core/molecules/template_mapping_report biln="A-A-A" \
            template_id=<id> scaffold_mappings:='[{"enabled": true, "chain_id": "A",
            "start": 1, "end": 3, "offset": 0, "manual_masks": [], "seq_idx": 0}]'
    """
    payload = request.get_json(silent=True) or {}

    biln = payload.get("biln")
    if not biln:
        return _error_response("Missing 'biln'", 400)
    template_id = payload.get("template_id")
    if not template_id:
        return _error_response("Missing 'template_id'", 400)

    db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"
    owner_id = (
        payload.get("owner_id")
        or request.args.get("owner_id")
        or _get_session_id_from_request(payload)
    )

    try:
        report = pypept_service.template_mapping_report(
            biln,
            template_id,
            payload.get("scaffold_mappings"),
            db_name=db_name,
            owner_id=owner_id,
        )
    except ValueError as exc:
        return _error_response(str(exc), 400)
    except Exception as exc:
        logger.exception("Template mapping report failed")
        return _error_response(f"Template mapping report failed: {exc}", 500)

    return (
        jsonify(
            {
                "status": "success",
                "data": report,
                "meta": {"timestamp": datetime.now().isoformat() + "Z"},
            }
        ),
        200,
    )


@bp.route("/molecules/generate_3d_from_template", methods=["POST"])
def generate_conformer_from_template():
    payload = request.get_json(silent=True) or {}

    biln = payload.get("biln")
    if not biln:
        return _error_response("Missing 'biln'", 400)

    template_id = payload.get("template_id")
    if not template_id:
        return _error_response("Missing 'template_id'", 400)

    scaffold_mappings = payload.get("scaffold_mappings")
    embed_params = payload.get(
        "embed_params", {"use_random_coords": True, "timeout": 50}
    )

    db_name = payload.get("db_name") or request.args.get("db_name") or "pepedit"
    owner_id = payload.get("owner_id") or request.args.get("owner_id")

    # Session handling: use provided session_id or create a new one
    session_id = _get_session_id_from_request(payload)
    if not session_id:
        session_id = owners_service.generate_owner_id()
        try:
            owners_service.create_owner_id(
                owner_id=session_id, db_name=db_name, user_id=None
            )
        except Exception:
            logger.warning(
                f"Failed to create session {session_id}, job will be sessionless"
            )
            session_id = None
    else:
        try:
            owners_service.get_owner_id(
                owner_id=session_id, db_name=db_name, touch=True
            )
        except Exception:
            pass

    # Convenience: if a session_id is present but owner_id isn't, default owner_id
    # to the session_id so monomer lookup uses the personal/session scope.
    if not owner_id and session_id:
        owner_id = session_id

    query_params = request.args
    no_hydrogens = query_params.get("no_hydrogens", "true").lower() == "true"
    is_protonated = query_params.get("is_protonated", default="false").lower() == "true"
    ph_value = query_params.get("ph_value", default=7.4, type=float)

    job_id = str(uuid.uuid4())
    task_payload = dict(payload)
    task_payload.update(
        {
            "db_name": db_name,
            "owner_id": owner_id,
            "session_id": session_id,
            "no_hydrogens": no_hydrogens,
            "is_protonated": is_protonated,
            "ph_value": ph_value,
            "template_id": template_id,
            "scaffold_mappings": scaffold_mappings,
            "embed_params": embed_params,
        }
    )

    try:
        ttl_days = int(getattr(Config, "CONFORMER_JOBS_TTL_DAYS", 30))
    except Exception:
        ttl_days = 30

    try:
        create_job(
            job_id=job_id,
            db_name=db_name,
            owner_id=owner_id,
            session_id=session_id,
            ttl_days=ttl_days,
            inputs={"payload": task_payload, "query_params": query_params.to_dict()},
        )
    except Exception as exc:
        logger.exception("Failed to create conformer-from-template job")
        return _error_response(f"Failed to create job: {exc}", 500)

    try:
        from app.tasks.conformer_tasks import generate_conformer_from_template_task

        async_result = generate_conformer_from_template_task.apply_async(
            args=[job_id, task_payload],
            task_id=job_id,
        )
        update_job(
            job_id=job_id,
            db_name=db_name,
            celery_task_id=async_result.id,
        )
    except Exception as exc:
        logger.exception("Failed to enqueue conformer-from-template job")
        update_job(
            job_id=job_id,
            db_name=db_name,
            state="failed",
            error={"type": type(exc).__name__, "message": str(exc)},
        )
        return _error_response(f"Failed to enqueue job: {exc}", 503)

    session_param = f"?session_id={session_id}" if session_id else ""
    return (
        jsonify(
            {
                "status": "success",
                "data": {
                    "session_id": session_id,
                    "job_id": job_id,
                    "status_url": f"/api/core/molecules/conformer_jobs/{job_id}{session_param}",
                    "cancel_url": f"/api/core/molecules/conformer_jobs/{job_id}/cancel{session_param}",
                    "session_jobs_url": (
                        f"/api/db/sessions/{session_id}/conformer_jobs"
                        if session_id
                        else None
                    ),
                },
                "meta": {"timestamp": datetime.now().isoformat() + "Z"},
            }
        ),
        202,
    )

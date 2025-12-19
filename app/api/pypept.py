from pathlib import Path
import json
from flask import Blueprint, jsonify, request
from datetime import datetime
import uuid

from app.config import Config
from app.services import pypept_service, utils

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
    secondary_structure, error = pypept_service.predict_secondary_structure(
        sequence=sequence
    )

    result = {"data": secondary_structure, "error": error}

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
        ph_value = float(request.args.get("ph_value", 7.4))
        db_name = request.args.get("db_name") or "pepedit"
        owner_id = request.args.get("owner_id")

        logger.info(f"pH value for protonation: {ph_value}")

        if not sequence:
            return jsonify({"error": "No sequence provided"}), 400

        # Compute 2d depiction
        svg, molecule, smiles, helm, _sdf2 = pypept_service.generate_2d_depiction(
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
        )

        # Build response
        response = {
            "status": "success",
            "data": {
                "svg": svg,
                "monomers": molecule.monomers,
                "smiles": smiles,
                "helm": helm,
                "sdf": _sdf2,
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
    """ Generate 3D conformer from BILN with secondary structure constraints.

        Expects JSON body with keys:
        - biln: str, the BILN sequence
        - ss_constraints: list[str], secondary structure constraint letters ('H', 'E', '-')

        Query parameters:
        - predict_ss: bool, whether to predict secondary structure if not provided (default: false)
        - no_hydrogens: bool, whether to exclude hydrogens in the output (default: true)
        - ph_value: float, pH value for protonation state (default: 7.4)
        - is_protonated: bool, whether to protonate the molecule (default: false)

        Returns JSON response with status, data (including pdb string), and metadata.

        HTTPIE example:
        http POST :5000/api/molecules/generate_3d_with_ss \
            predict_ss:=true no_hydrogens:=true ph_value:=7.4 is_protonated:=false \
            biln="A-A-dI-A-A.A-C" \
            ss_constraints:='["-----", "HH"]'
    """
    try:
        data = request.get_json()
        biln = data.get("biln", None)
        ss_constraints = data.get("ss_constraints", None)
        embed_params = data.get("embed_params", {"use_random_coords": True, "timeout": 80})

        db_name = data.get("db_name") or request.args.get("db_name") or "pepedit"
        owner_id = data.get("owner_id") or request.args.get("owner_id")

        # Extract query parameters
        query_params = request.args
        no_hydrogens = query_params.get("no_hydrogens", "true").lower() == "true"
        ph_value = query_params.get("ph_value", default=7.4, type=float)
        is_protonated = query_params.get("is_protonated", default="true").lower() == "true"

        print("Parameters received:", json.dumps(data, indent=2))

        result, rd_mol = pypept_service.generate_conformer(
            biln=biln,
            constraints=ss_constraints,
            no_hydrogens=no_hydrogens,
            is_protonated=is_protonated,
            ph_value=ph_value,
            db_name=db_name,
            owner_id=owner_id,
            embed_params=embed_params,
        )

        logger.info("Conformer generation result: %s", result)
        if result is False:
            response = {
                "status": "error",
                "message": "Failed to generate conformer with secondary structure constraints.",
                "meta": {
                    "timestamp": datetime.now().isoformat() + "Z",
                    "error_code": 500,
                },
            }
            logger.error("Failed to generate conformer with secondary structure constraints.")
            return jsonify(response), 500
        
    
        response = {
            "status": "success",
            "data": rd_mol.GetPropsAsDict(),
            "meta": {
                "timestamp": datetime.now().isoformat() + "Z",
                "inputs": data,
                "query_params": query_params.to_dict(),
            },
        }
        return response, 200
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

@bp.route("/molecules/generate_3d_from_template", methods=["POST"])
def generate_conformer_from_template():
    try:
        data = request.get_json()
        biln = data.get("biln", None)
        template_id = data.get("template_id", None)
        scaffold_mappings = data.get("scaffold_mappings", None)
        embed_params = data.get("embed_params", {"use_random_coords": True, "timeout": 80})

        db_name = data.get("db_name") or request.args.get("db_name") or "pepedit"
        owner_id = data.get("owner_id") or request.args.get("owner_id")

        # Extract query parameters
        query_params = request.args
        no_hydrogens = query_params.get("no_hydrogens", "true")
        no_hydrogens = no_hydrogens.lower() == "true"
        is_protonated = query_params.get("is_protonated", "false")
        is_protonated = is_protonated.lower() == "true"
        ph_value = query_params.get("ph_value", default=7.4, type=float)

        success, pdb_string, rd = pypept_service.generate_conformer_from_template(
            biln=biln,
            template_id=template_id,
            scaffold_mappings=scaffold_mappings,
            no_hydrogens=no_hydrogens,
            is_protonated=is_protonated,
            ph_value=ph_value,
            db_name=db_name,
            owner_id=owner_id,
            embed_params=embed_params,
        )

        # if pdb_string is None or not success:
        #     return _error_response("Failed to generate conformer from template.", 500)
        if pdb_string is None:
            response = {
                "status": "error",
                "message": "Failed to generate conformer from template. Please relax your constraints or check your inputs.",
                "meta": {
                    "timestamp": datetime.now().isoformat() + "Z",
                    "error_code": 200,
                },
            }
            logger.error("Failed to generate conformer from template.")
            return jsonify(response), 200

        
        response = {
            "status": "success",
            "data": {
                "pdb": pdb_string,
            },
            "meta": {
                "timestamp": datetime.now().isoformat() + "Z",
                "inputs": data,
                "query_params": query_params.to_dict(),
            },
        }

        # return post data for testing
        return jsonify(response), 200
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


import datetime
from flask import Blueprint, jsonify, request

from app.services import pypept_service


bp = Blueprint('pypept', __name__)


@bp.route('/conversions/helm-to-biln', methods=['POST'])
def convert_helm_to_biln():
    # Assuming the sequence is sent in the JSON body of the request
    data = request.get_json()
    sequence = data.get('sequence', None)
    
    if sequence is None:
        return jsonify({"error": "No sequence provided"}), 400

    # Your conversion logic here
    conversion, error = pypept_service.format_to(sequence=sequence, format_dest="biln")

    result = {
        'data': conversion,
        'error': error
    }

    return jsonify(result)


@bp.route('/conversions/biln-to-helm', methods=['POST'])
def convert_biln_to_helm():
    # Assuming the sequence is sent in the JSON body of the request
    data = request.get_json()
    sequence = data.get('sequence')
    
    if sequence is None:
        return jsonify({"error": "No sequence provided"}), 400

    # Your conversion logic here
    conversion, error = pypept_service.format_to(sequence=sequence, format_dest="helm")

    result = {
        'data': conversion,
        'error': error
    }

    return jsonify(result)


@bp.route('/conversions/smiles-to-biln', methods=['POST'])
def convert_biln_to_smiles():
    # Assuming the sequence is sent in the JSON body of the request
    data = request.get_json()
    sequence = data.get('sequence', None)
    
    if sequence is None:
        return jsonify({"error": "No sequence provided"}), 400

    # convert to smiles
    conversion, error = pypept_service.format_to(sequence=sequence, format_dest="smiles")

    result = {
        'data': conversion,
        'error': error
    }

    return jsonify(result)


@bp.route('/pdb_from_seq', methods=['POST'])
def get_pdb_from_sequence():
    # Assuming the sequence is sent in the JSON body of the request
    data = request.get_json()
    sequence = data.get('sequence')
    
    if sequence is None:
        return jsonify({"error": "No sequence provided"}), 400

    # get pdb as a string
    pdb_string, error = pypept_service.get_pdb(biln_sequence=sequence)

    result = {
        'data': pdb_string,
        'error': error
    }

    return jsonify(result)


@bp.route('/predict_secondary_structure', methods=['POST'])
def predict_secondary_structure():
    # Assuming the sequence is sent in the JSON body of the request
    data = request.get_json()
    sequence = data.get('sequence')
    
    if sequence is None:
        return jsonify({"error": "No sequence provided"}), 400

    # predict secondary structure
    secondary_structure, error = pypept_service.predict_secondary_structure(sequence=sequence)

    result = {
        'data': secondary_structure,
        'error': error
    }

    return jsonify(result)


@bp.route('/generate_secondary_structure', methods=['POST'])
def generate_secondary_structure():
    # Assuming the sequence is sent in the JSON body of the request
    data = request.get_json()
    print(data)
    sequence = data.get('sequence', None)
    seq_structure = data.get("ss_value", None)
    
    if not sequence:
        return jsonify({"error": "No sequence provided"}), 400
    if not seq_structure:
        print("No secondary structure (ss_value) provided...")
        # predict secondary structure
        try:
            seq_structure, error = pypept_service.predict_secondary_structure(sequence=sequence)
        except:
            print("Error in predicting the secondary structure...")
            return jsonify({data: "", error: "Error in predicting the secondary structure..."}), 400

    # predict secondary structure
    pdb_string, error = pypept_service.generate_secondary_structure(sequence=sequence, sec_struct=seq_structure)

    result = {
        'data': pdb_string,
        'error': error
    }

    return jsonify(result)


from pymongo.errors import PyMongoError


@bp.route('/molecules/depiction/2d', methods=['GET'])
def generate_peptide_2d_depiction():
    try:
        # Extract query parameters 
        sequence = request.args.get('sequence', None)
        mode = request.args.get('mode', 'local')
        mode = mode.lower() if mode in ('local', 'rdkit') else 'local'
        svg_structure = request.args.get('svg-structure', 'modified')
        svg_structure = svg_structure.lower() if svg_structure in ('modified', 'original') else 'modified'
        width = request.args.get('width', 400)
        height = request.args.get('height', 400)
        is_atom_indices = request.args.get('show-atom-indices', 'false')
        is_atom_indices = is_atom_indices.lower() == 'true'

        if not sequence:
            return jsonify({"error": "No sequence provided"}), 400
        
        # Compute 2d depiction
        svg, molecule = pypept_service.generate_2d_depiction(
            sequence=sequence,
            mode=mode,
            svg_structure=svg_structure,
            width=width,
            height=height,
            is_atom_indices=is_atom_indices
        )

        # print(svg)
        
        # Build response
        response = {
            "status": "success",
            "data": {'svg': svg, 'monomers': molecule.monomers},
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z"
            }
        }
        return jsonify(response), 200
    except PyMongoError as ce:
        return jsonify({
            "status": "error",
            "message": f"Database connection error: {str(ce)}",
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z",
                "error_code": 500
            }
        }), 500
    except ValueError as e:
        return jsonify({
            "status": "error",
            "message": f"Invalid query parameter values: {str(e)} ",
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z",
                "error_code": 400
            }
        }), 400
    except Exception as e:
        return jsonify({
            "status": "error",
            "message": f"An unexpected error occurred: {str(e)}",
            "meta": {
                "timestamp": datetime.datetime.now().isoformat() + "Z",
                "error_code": 500
            }
        }), 500

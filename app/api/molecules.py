
import json
import math
from flask import Blueprint, Response, request, jsonify
import cairosvg

from rdkit import Chem
from rdkit.Chem import Draw, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

from app.lib.molecules import format_svg
from app.services.molecules_service import (
    annotate_dummy_atoms,
    analyze_stereocenters,
    apply_stereocenters,
    classify_molecule,
    preview_stereocenters,
    get_molblock,
)
from app.services.sdf_validation import (
    validate_sdf,
    functional_check_monomer_sdf,
    functional_check_monomer_sdf_batch,
)

bp = Blueprint('molecules', __name__)


def _stereo_svg_for_mol(mol: Chem.Mol, *, centers: list[dict], width: int = 520, height: int = 420) -> str:
    """Return SVG with chiral atoms highlighted and atom indices shown."""
    chiral_atom_idxs = [int(c["atom_idx"]) for c in centers if "atom_idx" in c]

    # Label only chiral atoms with their atom index.
    for idx in chiral_atom_idxs:
        try:
            mol.GetAtomWithIdx(idx).SetProp("atomNote", str(idx))
        except Exception:
            pass

    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(mol, clearConfs=True)
    try:
        rdDepictor.NormalizeDepiction(mol)
    except Exception:
        pass

    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    opts = drawer.drawOptions()
    opts.addAtomIndices = False
    opts.minFontSize = 10
    opts.maxFontSize = 18

    highlight_colors = {idx: (0.95, 0.8, 0.15) for idx in chiral_atom_idxs}
    drawer.DrawMolecule(
        mol,
        highlightAtoms=chiral_atom_idxs,
        highlightAtomColors=highlight_colors,
    )
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


@bp.route('/status', methods=['GET'])
def status():
    return jsonify({'status': 200, 'message': 'Molecules endpoint is working...'}), 200


@bp.route('/svg-rendering', methods=['POST'])
def generate_svg():
    """

    Usage:
        - with query params:
            POST /generate-svg?smiles=C1=CC=CC=C1&width=400&height=400&addBondIndices=false
        - with json body:
            {"smiles": "C1=CC=CC=C1"}
    Returns:
        _type_: _description_

    HTTPie example:
        http POST :5000/api/molecules/svg-rendering smiles==C1=CC=CC=C1 width==400 height==400 add_bond_indices==false
    """
    is_explicit_only = request.args.get("h_explicit_only", 'true').lower() == 'true'
    is_bond_indices = request.args.get('add_bond_indices', 'false').lower() == 'true'
    is_atom_indices = request.args.get('add_atom_indices', 'false').lower() == 'true'
    is_annotate_dummy_atoms = request.args.get('is_annotate_dummy_atoms', 'false').lower() == 'true'
    optimize_2d = request.args.get("optimize_2d", "true").lower() == "true"
    is_add_h = request.args.get("is_add_h", 'true').lower() == 'true'
    is_remove_h = request.args.get("is_remove_h", 'false').lower() == 'true'
    metadata = {}
    
    # Access JSON data if available
    data = request.json or {}
    
    # Try to get 'smiles' from JSON body or query parameters
    smiles = data.get('smiles') or request.args.get('smiles')

    if not smiles:
        return jsonify({'error': 'SMILES string is required'}), 400

    if isinstance(smiles, str):
        smiles = [smiles]

    # Generate the molecule from the SMILES string
    try:
        mols = [Chem.MolFromSmiles(x) for x in smiles]
    except:
        return jsonify({'error': 'Invalid SMILES string'}), 400
    
    if is_add_h:
        mols = [Chem.AddHs(x, explicitOnly=is_explicit_only) for x in mols]

    if is_remove_h:
        mols = [Chem.RemoveHs(x) for x in mols]

    if is_annotate_dummy_atoms:
        modified_mols = [annotate_dummy_atoms(x) for x in smiles]
        metadata['r_groups'], mols = zip(*[(x['r_groups'], x['modified_mol']) for x in modified_mols])


    if optimize_2d:
        # Prefer CoordGen (cleaner depictions for big/branched molecules)
        try:
            rdDepictor.SetPreferCoordGen(True)
        except Exception:
            pass

        for m in mols:
            if m is None:
                continue
            # Ensure fresh 2D coords (avoid reusing odd conformers/layouts)
            rdDepictor.Compute2DCoords(m, clearConfs=True)
            try:
                rdDepictor.NormalizeDepiction(m)
            except Exception:
                pass


    # Instantiate a drawer object
    n_cols = int(request.args.get('mols_per_row', 1))
    n_rows = math.ceil(len(mols) / n_cols)
    width = int(request.args.get('width', 800))
    height = int(request.args.get('height', 800))

    drawer = rdMolDraw2D.MolDraw2DSVG(width=width, height=height)
    drawer_options = drawer.drawOptions()

    # Handle additional query parameters for drawing options
    drawer_options.addBondIndices = is_bond_indices
    drawer_options.addAtomIndices = is_atom_indices
    drawer_options.minFontSize = int(request.args.get('min_font_size', 8))
    drawer_options.maxFontSize = int(request.args.get('max_font_size', 16))

    # Generate the SVG image
    svg = Draw.MolsToGridImage(
        mols,
        useSVG=True,
        molsPerRow=n_cols,
        subImgSize=(width, height),
        drawOptions=drawer_options
    )
    
    if request.args.get("format_svg"):
        kwargs = {
            'size': (width, height),
            'grid': (n_rows, n_cols),
        }
        svg = format_svg(svg_content=svg, **kwargs)

    response = {'data': svg, 'metadata': metadata}

    return jsonify(response), 200


@bp.route('/fragmentation', methods=['POST'])
def fragment_molecule():

    # Access JSON data if available
    data = request.json or {}
    
    # Try to get 'smiles' and 'bond' from JSON body or query parameters
    smiles = data.get('smiles') or request.args.get('smiles')
    bond_list = data.get('bonds') or request.args.get('bonds')

    try:
        bond_list = list(map(int, bond_list))
    except:
        return jsonify({'error': 'Bonds integer list is required'}), 400

    if not smiles:
        return jsonify({'error': 'SMILES string is required'}), 400

    # Generate the molecule from the SMILES string
    mol = Chem.MolFromSmiles(smiles)
    mol = Chem.AddHs(mol, explicitOnly=request.args.get("h_explicit_only", 'false').lower() == 'true')

    if mol is None:
        return jsonify({'error': 'Invalid SMILES string'}), 400    

    fragments = Chem.FragmentOnBonds(mol, bondIndices=bond_list, addDummies=True)
    splitted_fragments = Chem.GetMolFrags(fragments, asMols=True)

    response = {'data': [Chem.MolToSmiles(x) for x in splitted_fragments]}

    return jsonify(response), 200


@bp.route('/molblock', methods=['POST'])
def generate_molblock():
    # Access JSON data if available
    data = request.json or {}
    smiles =  data.get('smiles')
    form_data = data.get('form')

    molblock = get_molblock(smiles=smiles, data=form_data)
    response = {'data': molblock}

    return jsonify(response), 200


@bp.route('/classify', methods=['POST'])
def classify():
    """Classify a molecule from SMILES (amino-acid, cap, or other)."""
    payload = request.json or {}
    smiles = payload.get('smiles') or request.args.get('smiles')

    if not smiles:
        return jsonify({'error': 'SMILES string is required'}), 400

    try:
        result = classify_molecule(smiles)
    except ValueError as e:
        return jsonify({'error': str(e)}), 400
    except Exception as e:
        return jsonify({'error': 'Ensure your SMILES is valid.'}), 400

    return jsonify({'data': result}), 200


@bp.route('/validate-sdf', methods=['POST'])
def validate_sdf_endpoint():
    """Validate one-or-more monomer SDF records (static checks + optional functional check).

    Request JSON:
        {
            "sdf": "<SDF string>",           # required – may contain 1..N $$$$-delimited records
            "strict": true,                   # optional (default true)
            "functional_check": false,        # optional (default false)
            "owner_id": null                  # optional (for functional check scope)
        }

    Response 200:
        {
            "data": {
                "valid":        bool,
                "record_count": int,
                "records": [
                    {
                        "index": int,
                        "valid": bool,
                        "errors": [...],
                        "warnings": [...],
                        "parsed_tags": {...} | null,
                        "functional_check": {...} | null
                    }
                ],
                "summary": { "valid_records": int, "invalid_records": int, "warning_records": int },
                "errors":      [...],         # global / payload-level errors
                "warnings":    [...],         # global / payload-level warnings
                "parsed_tags": {...} | null   # backward-compat: records[0].parsed_tags when record_count==1
            }
        }
    """
    from flask import current_app

    payload = request.json or {}
    sdf_text = payload.get('sdf') or payload.get('sdf_content') or ''

    if not sdf_text or not isinstance(sdf_text, str) or not sdf_text.strip():
        return jsonify({'error': 'SDF content is required.'}), 400

    # --- Payload size guard ---
    max_bytes = current_app.config.get('MAX_VALIDATE_SDF_BYTES', 10 * 1024 * 1024)
    if len(sdf_text.encode('utf-8', errors='replace')) > max_bytes:
        return jsonify({
            'error': f'SDF payload exceeds maximum allowed size ({max_bytes / (1024 * 1024):.0f} MB).'
        }), 413

    strict = payload.get('strict', True)
    if isinstance(strict, str):
        strict = strict.lower() not in ('false', '0', 'no')

    run_functional = payload.get('functional_check', False)
    if isinstance(run_functional, str):
        run_functional = run_functional.lower() in ('true', '1', 'yes')

    owner_id = payload.get('owner_id')

    # --- Static validation (supports 1..N records) ---
    result = validate_sdf(sdf_text, strict=bool(strict))

    # --- Optional functional check (batch-optimised) ---
    if run_functional:
        records = result.get('records', [])
        if result['valid'] and records:
            fc_results = functional_check_monomer_sdf_batch(
                sdf_text, records, owner_id=owner_id,
            )
            # Attach per-record and update overall validity
            for rec, fc in zip(records, fc_results):
                rec['functional_check'] = fc
                if not fc['ok']:
                    rec['valid'] = False
                    rec['errors'].append({
                        'code': f"functional_check_{fc['stage']}",
                        'message': f"Functional check failed at stage '{fc['stage']}': {fc['error']}",
                    })
            # Recompute overall validity + summary
            valid_count = sum(1 for r in records if r['valid'])
            result['valid'] = (valid_count == len(records)) and len(result.get('errors', [])) == 0
            result['summary']['valid_records'] = valid_count
            result['summary']['invalid_records'] = len(records) - valid_count
        else:
            for rec in records:
                rec['functional_check'] = {
                    'ok': False,
                    'stage': 'skipped',
                    'error': 'Functional check skipped because static validation failed.',
                }
    else:
        for rec in result.get('records', []):
            rec['functional_check'] = None

    return jsonify({'data': result}), 200


@bp.route('/stereo/analyze', methods=['POST'])
def stereo_analyze():
    """Build capped molecule, assign stereo, return chiral centers + SVG preview."""
    payload = request.json or {}
    smiles = payload.get('smiles')
    form_data = payload.get('form') or {}

    if not smiles:
        return jsonify({'error': 'SMILES string is required'}), 400

    try:
        res = analyze_stereocenters(smiles=smiles, data=form_data)
        capped_mol = res['capped_mol']
        centers = res['centers']
        svg = _stereo_svg_for_mol(capped_mol, centers=centers)
    except Exception as e:
        return jsonify({'error': str(e)}), 400

    return jsonify({'data': {'centers': centers, 'svg': svg}}), 200


@bp.route('/stereo/apply', methods=['POST'])
def stereo_apply():
    """Apply user-selected stereochemistry and return final molblock/SDF."""
    payload = request.json or {}
    smiles = payload.get('smiles')
    form_data = payload.get('form') or {}
    stereo = payload.get('stereo') or {}

    if not smiles:
        return jsonify({'error': 'SMILES string is required'}), 400

    try:
        target = {int(k): str(v) for k, v in stereo.items()}
    except Exception:
        return jsonify({'error': 'Invalid stereo mapping (expected {atom_idx: "R"|"S"})'}), 400

    try:
        molblock = apply_stereocenters(smiles=smiles, data=form_data, target_cip=target)
    except Exception as e:
        return jsonify({'error': str(e)}), 400

    return jsonify({'data': {'molblock': molblock}}), 200


@bp.route('/stereo/preview', methods=['POST'])
def stereo_preview():
    """Preview updated stereochemistry by returning an updated capped SVG + centers.

    Intended for "live" UI updates when the user toggles R/S (debounce on client).
    """
    payload = request.json or {}
    smiles = payload.get('smiles')
    form_data = payload.get('form') or {}
    stereo = payload.get('stereo') or {}

    if not smiles:
        return jsonify({'error': 'SMILES string is required'}), 400

    try:
        target = {int(k): str(v) for k, v in stereo.items()}
    except Exception:
        return jsonify({'error': 'Invalid stereo mapping (expected {atom_idx: "R"|"S"})'}), 400

    try:
        res = preview_stereocenters(smiles=smiles, data=form_data, target_cip=target)
        capped_mol = res['capped_mol']
        centers = res['centers']
        svg = _stereo_svg_for_mol(capped_mol, centers=centers)
    except Exception as e:
        return jsonify({'error': str(e)}), 400

    return jsonify({'data': {'centers': centers, 'svg': svg}}), 200


@bp.route('/svg-to-png', methods=['POST'])
def svg_to_png():
    """Convert an SVG string to a PNG image.

    Accepts the SVG as the raw request body (Content-Type: image/svg+xml or
    text/plain) or as a JSON payload with an "svg" key.

    Query parameters:
      - width  (int, optional): Output PNG width in pixels (default: 800, max: 4096).
      - height (int, optional): Output PNG height in pixels (default: 800, max: 4096).

    Returns:
      - 200 with Content-Type: image/png on success.
      - 400 if no SVG content is provided or conversion fails.
    """
    # Extract SVG content from body
    content_type = request.content_type or ''
    if 'json' in content_type:
        payload = request.get_json(silent=True) or {}
        svg_content = payload.get('svg', '')
    else:
        svg_content = request.get_data(as_text=True)

    if not svg_content or not svg_content.strip():
        return jsonify({'error': 'No SVG content provided'}), 400

    # Parse optional dimensions
    try:
        width = min(int(request.args.get('width', 800)), 4096)
        height = min(int(request.args.get('height', 800)), 4096)
    except (ValueError, TypeError):
        return jsonify({'error': 'Invalid width or height'}), 400

    try:
        png_bytes = cairosvg.svg2png(
            bytestring=svg_content.encode('utf-8'),
            output_width=width,
            output_height=height,
        )
    except Exception as e:
        return jsonify({'error': f'SVG to PNG conversion failed: {e}'}), 400

    return Response(png_bytes, mimetype='image/png')


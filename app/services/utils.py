import io
from lxml import etree
from pathlib import Path
import re
import zipfile

from flask import request

from pypeptdb.log import get_logger
logger = get_logger(__name__)


# ---------------------------------------------------------------------------
# Reusable request-context helpers
# ---------------------------------------------------------------------------

def get_session_id_from_request(payload: dict | None = None) -> str | None:
    """Extract session_id from payload, query param, or header."""
    if payload:
        sid = payload.get("session_id")
        if sid:
            return sid
    return request.args.get("session_id") or request.headers.get("X-Session-Id")


def get_client_ip() -> str:
    """Extract the real client IP behind a reverse proxy.

    Priority: X-Forwarded-For (leftmost) > X-Real-IP > remote_addr.
    With ProxyFix enabled, ``request.remote_addr`` already reflects
    X-Forwarded-For, but we keep explicit header checks as a safety net.
    """
    xff = request.headers.get("X-Forwarded-For")
    if xff:
        # Leftmost IP is the original client
        ip = xff.split(",")[0].strip()
        if ip:
            return ip

    real_ip = request.headers.get("X-Real-IP")
    if real_ip:
        return real_ip.strip()

    return request.remote_addr or ""


def modify_svg(
        svg_content: str,
        residue_from_atom: dict,
        all_attachment_atom_indices: dict,
        bounds_data: list
        ) -> str:

    # Strip leading whitespace and encode to bytes.
    clean_svg = io.BytesIO(svg_content.lstrip().encode('iso-8859-1'))
    
    # Parse the SVG from the bytes stream.
    parser = etree.XMLParser(remove_blank_text=True)
    tree = etree.parse(clean_svg, parser)
    root = tree.getroot()

    # Compile a regex to find atom indices in a class string, e.g. "atom-5".
    atom_regex = re.compile(r'^atom-(\d+)')
    
    # Regex to find bond paths (looking for "bond-" token).
    bond_regex = re.compile(r'^bond-.*')

    # Define the namespace map.
    ns = {'svg': 'http://www.w3.org/2000/svg'}


    # --- Step 1: Group paths by residue (and mark attachment atom paths) ---
    residue_groups = {}
    for path in root.xpath(".//svg:path", namespaces=ns):
        class_attr = path.get("class")
        if not class_attr:
            continue

        # Get all atom indices in the class string
        atoms_found = re.findall(r'atom-(\d+)', class_attr)
        atom_indices = [int(idx) for idx in atoms_found]

        # Skip paths without atoms
        if not atom_indices:
            continue

        # If any atom is in attachment set, add r-group classes
        if any(idx in all_attachment_atom_indices for idx in atom_indices):
            for idx in atom_indices:
                if idx in all_attachment_atom_indices:
                    parent_residue = residue_from_atom.get(idx, "unknown")
                    if parent_residue == "unknown":
                        continue
                    rgroup_idx = all_attachment_atom_indices[idx]
                    # Avoid duplicating class names
                    extra_class = f"r-group {parent_residue}_{rgroup_idx}"
                    if extra_class not in class_attr:
                        class_attr += f" r-group {parent_residue}_{rgroup_idx}"
            path.set("class", class_attr)

        # Check if all atoms in the path belong to the same residue
        residues = {residue_from_atom.get(idx, "unknown") for idx in atom_indices}
        # Discard atoms with no known residue
        residues.discard("unknown")

        if len(residues) == 1:
            residue = residues.pop()
            if residue not in residue_groups:
                g = etree.Element("g")
                g.set("class", f"residue-{residue}")
                residue_groups[residue] = g
                root.append(g)
            parent = path.getparent()
            if parent is not None:
                parent.remove(path)
            residue_groups[residue].append(path)
        else:
            # Leave bond if it connects atoms from different residues
            continue


    # --- Step 2: Within each residue group, subgroup r-group atom paths by their atom class ---
    for residue, group in residue_groups.items():
        # Dictionary: key is atom class (e.g., "atom-8"), value is list of child paths.
        atom_groups = {}
        # Use list() to avoid modifying the collection during iteration.
        for child in list(group):
            if child.tag.endswith("path"):
                c = child.get("class") or ""
                # Consider only paths that have "r-group" and "atom-" but not "bond-"
                if "r-group" in c and "atom-" in c and "bond-" not in c:
                    indices = c.split()[-1]
                    new_class = c.replace(f"{indices}", f"indices_{indices}")
                    logger.debug(new_class)

                    atom_groups.setdefault(new_class, []).append(child)
                    group.remove(child)

        # For each unique atom class, create a subgroup.
        for atom_class, children in atom_groups.items():
            subgroup = etree.Element("g")
            # Set the subgroup's classes to "r-group" and the specific atom class.
            subgroup.set("class", f"r-group {atom_class}")
            for child in children:
                subgroup.append(child)
            group.append(subgroup)


    # --- Step 3: Process bounds-of-interest for bond paths ---
    # For each bound in bounds_data, we will group matching bond paths.
    for bound in bounds_data:
        bound_atoms = set(bound["atoms"])  # e.g. {3, 5}
        # Build class strings from the bound info.
        atoms_str = "atoms_" + "-".join(str(x) for x in bound_atoms)
        residues_str = "residues_" + "_".join(bound["residues"])
        rgroups_str = "rgroups_" + "_".join(str(x+1) for x in bound["rgroups_index"])
        type_str = f"type-{bound['bound_type']}"
        new_group_class = f"bond {atoms_str} {residues_str} {rgroups_str} {type_str}"
        
        bound_group = etree.Element("g")
        bound_group.set("class", new_group_class)
        
        matching_paths = []
        # Iterate over all <path> elements.
        for path in root.xpath(".//svg:path", namespaces=ns):
            class_attr = path.get("class")
            if not class_attr:
                continue
            # Only consider bond paths: check with bond_regex.
            if not bond_regex.search(class_attr):
                continue
            # Extract all atom indices from the class.
            path_atoms = set(int(x) for x in re.findall(r'atom-(\d+)', class_attr))
            # If bound_atoms is a subset of path_atoms, consider it a match.
            if bound_atoms.issubset(path_atoms):
                matching_paths.append(path)
        if matching_paths:
            for p in matching_paths:
                parent = p.getparent()
                if parent is not None:
                    parent.remove(p)
                bound_group.append(p)
            root.append(bound_group)


    # Write the modified tree to a BytesIO buffer.
    output_buffer = io.BytesIO()
    tree.write(output_buffer, pretty_print=True, xml_declaration=True, encoding="utf-8")
    
    # Decode and return the modified SVG string.
    modified_svg = output_buffer.getvalue().decode("utf-8")
    return modified_svg


# <?xml version='1.0' encoding='UTF-8'?>
# <svg xmlns="http://www.w3.org/2000/svg" xmlns:rdkit="http://www.rdkit.org/xml" xmlns:xlink="http://www.w3.org/1999/xlink" version="1.1" baseProfile="full" xml:space="preserve" width="400px" height="400px" viewBox="0 0 400 400">
# <!-- END OF HEADER -->
# <rect style="opacity:1.0;fill:#FFFFFF;stroke:none" width="400.0" height="400.0" x="0.0" y="0.0"> </rect>
# <path class="bond-0 atom-1 atom-0" d="M 112.0,228.9 L ... stroke-opacity:1"/>
# <path class="bond-0 atom-1 atom-0" d="M 112.3,232.3 L ... stroke-opacity:1"/>
# <path class="bond-0 atom-1 atom-0" d="M 112.6,235.7 L ... stroke-opacity:1"/>
# <path class="bond-0 atom-1 atom-0" d="M 112.8,239.1 L ... stroke-opacity:1"/>
# <path class="bond-0 atom-1 atom-0" d="M 113.1,242.5 L ... stroke-opacity:1"/>
# <path class="bond-0 atom-1 atom-0" d="M 113.4,245.9 L ... stroke-opacity:1"/>
# ...
# <path class="bond-9 atom-9 atom-10" d="M 304.6,223.0 L ... stroke-opacity:1"/>
# <path class="bond-9 atom-9 atom-10" d="M 304.6,244.6 L ... stroke-opacity:1"/>
# <path class="bond-10 atom-3 atom-5" d="M 159.1,198.2 L ... stroke-opacity:1"/>
# <path class="bond-10 atom-3 atom-5" d="M 177.4,208.7 L ... stroke-opacity:1"/>
# <path d="M 110.9,224.9 L 111.8,225.5 L 114.1,224.1" style="fill:none;stroke:#000000;stroke-width:2.0px;stroke-linecap:butt;stroke-linejoin:miter;stroke-opacity:1;"/>
# <path d="M 156.7,199.5 L 159.1,198.2 L 160.0,198.7" style="fill:none;stroke:#000000;stroke-width:2.0px;stroke-linecap:butt;stroke-linejoin:miter;stroke-opacity:1;"/>
# <path d="M 252.4,198.7 L 253.3,198.2 L 255.7,199.5" style="fill:none;stroke:#000000;stroke-width:2.0px;stroke-linecap:butt;stroke-linejoin:miter;stroke-opacity:1;"/>
# <path d="M 298.2,224.0 L 300.5,225.3 L 301.4,224.8" style="fill:none;stroke:#000000;stroke-width:2.0px;stroke-linecap:butt;stroke-linejoin:miter;stroke-opacity:1;"/>
# <path class="note" d="M 98.3 ... 274.1 Q 100.4 274.1, 101.5 275.6 Q 102.5 277.2, 102.5 280.0 Q 102.5 282.8, 101.4 284.4 Q 100.4 285.9, 98.3 285.9 M 98.3 284.6 Q 99.5 284.6, 100.2 283.5 Q 100.9 282.3, 100.9 280.0 Q 100.9 277.7, 100.2 276.6 Q 99.5 275.4, 98.3 275.4 Q 97.0 275.4, 96.3 276.6 Q 95.7 277.7, 95.7 280.0 Q 95.7 282.3, 96.3 283.5 Q 97.0 284.6, 98.3 284.6 " fill="#000000"/>
# <path class="note" d="M 97.1 ... L 103.5 236.8 L 103.5 238.1 L 97.1 238.1 L 97.1 236.8 " fill="#000000"/>
# ...
# <path class="note" d="M 354.3...226.1 L 360.6 226.1 L 360.6 227.4 L 354.3 227.4 L 354.3 226.1 " fill="#000000"/>
# <path class="note" d="M 362.6...226.1 L 369.0 226.1 L 369.0 227.4 L 362.6 227.4 L 362.6 226.1 " fill="#000000"/>
# <g class="residue-A-0"><path class="atom-4" d="M 148.3 143.8 Q 148.3 138.2, 151.1 135.1 159.0 153.2 " fill="#FF0000"/>
# <g class="r-group atom-2 r-group indices_A-0_0"><path class="atom-2 r-group A-0_0" d="M 20.0 1L 20.0 186.7 " fill="#0000FF"/>
# <path class="atom-2 r-group A-0_0" d="M 42.6 209.0 Q 43.2 207.6, 44.5 206.8 Q 45.9, 8 L 42.6 209.0 " fill="#0000FF"/>
# <path class="atom-2 r-group A-0_0" d="M 59.5 186.7 L 67.1 198.9 Q 67.9 200.2, 609.8 L 55.9 186.7 L 59.5 186.7 " fill="#0000FF"/>
# </g></g><g class="residue-C-1"><path class="atom-5" d="M 201.2 213.8 L 208.7L 97.5 213.8 L 201.2 213.8 " fill="#0000FF"/>
# <path class="atom-5" d="M 197.2 239.2 L 200.4 239.2 L 200.4 249.1 L 212.4 L 197.2 239.2 " fill="#0000FF"/>
# <path class="atom-10" d="M 290.0 279.8 Q 290.0 274.3, 292.7 271.2 Q 295.4 297.0 289.2, 300.6 289.2 " fill="#FF0000"/>
# <g class="r-group atom-8 r-group indices_C-1_2"><path class="atom-8 r-group C-1_2" d="M 176.2 104.9 L 179.3 104.92 128.0 L 176.2 104.9 " fill="#CCCC00"/>
# <path class="atom-8 r-group C-1_2" d="M 199.6 124.4 Q 199.8 124.5, 200.9 125.0 Q 20 124.4 " fill="#CCCC00"/>
# </g><g class="r-group atom-11 r-group indices_C-1_1"><path class="atom-11 r-group C-1_1" d="M 337.1 198.1 Q 337.1 19 " fill="#FF0000"/>
# <path class="atom-11 r-group C-1_1" d="M 361.9 186.6 L 365.0 186.6 9.7 L 361.9 186.6 " fill="#FF0000"/>
# </g></g></svg>




def create_zip_bundle(pdb_path: Path, sdf_path: Path, smiles_path: Path, zip_output_path: Path, pdf_path: Path = None):
    """
    Creates a ZIP archive containing specified files if they exist.

    Args:
        pdb_path (Path): Path to the PDB file to include in the ZIP archive.
        sdf_path (Path): Path to the SDF file to include in the ZIP archive.
        smiles_path (Path): Path to the SMILES file to include in the ZIP archive.
        zip_output_path (Path): Path where the resulting ZIP archive will be saved.
        pdf_path (Path, optional): Path to the PDF file to include in the ZIP archive. Defaults to None.

    Notes:
        - Only files that exist at the specified paths will be added to the ZIP archive.
        - The `arcname` parameter is used to store files in the archive with their base names.
    """
    try:
        with zipfile.ZipFile(zip_output_path, mode='w') as zipf:
            if pdb_path.exists():
                zipf.write(pdb_path, arcname=pdb_path.name)
            if sdf_path.exists():
                zipf.write(sdf_path, arcname=sdf_path.name)
            if smiles_path.exists():
                zipf.write(smiles_path, arcname=smiles_path.name)
            if pdf_path and pdf_path.exists():
                zipf.write(pdf_path, arcname=pdf_path.name)
    except Exception as e:
        logger.error(f"Error zipping files: {e}")
        raise

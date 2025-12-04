import re
from typing import List, Tuple

from pypeptdb.core.sequence import Sequence, correct_pdb_atoms
from pypeptdb.core.molecule import Molecule
from pypeptdb.core.converter import Converter
from pypeptdb.core.conformer import Conformer, ConformerConstants
from pypeptdb.core.conformer import SecStructPredictor

# dimorphite module
from dimorphite_dl import protonate_smiles

# RDKit modules
from rdkit import Chem
from rdkit.Chem import MolToPDBBlock, rdDepictor, AllChem
from rdkit.Chem.rdchem import Mol

from pypeptdb.log import get_logger
logger = get_logger(__name__)


def format_svg(svg_content: str, size: Tuple|List=(300, 300), grid: Tuple|List=(1, 1)) -> str:
    """Format original SVG content generated from rdkit to a restructured SVG with additional classes and components.

    The restructuring includes:
    - Bundling of all related bonds inside an SVG group tag.
    - Adding a new path for each grouped bonds. That path is dedicated to highlight bonds on hovering over them.
    - Bundling different molecules inside an SVG group.
    - Adding a rect element just below each molecule group.

    Args:
        svg_content (str): Original SVG content from rdkit.

    Raises:
        ValueError: If opening or closing SVG tags are not found.

    Returns:
        str: Restructured SVG content.
    """

    import re

    # Regular expression to find all path elements
    path_regex = re.compile(r'(\s*<path[^>]*>)', re.MULTILINE)

    # Find all paths in the SVG content
    paths = path_regex.findall(svg_content)

    # Variables to keep track of molecules
    molecules = []
    current_molecule_paths = []
    collecting_atoms = False  # Flag to indicate we're collecting atom paths

    # Iterate over all paths
    for path_str in paths:
        # Check if the path is a bond or atom path
        class_match = re.search(r'class=[\'"]([^\'"]+)[\'"]', path_str)
        if class_match:
            class_attr = class_match.group(1)
            classes = class_attr.split()
            is_bond = any(cls.startswith('bond-') for cls in classes)
            is_atom = any(cls.startswith('atom-') for cls in classes)
            
            if is_bond:
                if collecting_atoms:
                    # We've encountered a bond after atoms; start a new molecule
                    molecules.append(current_molecule_paths)
                    current_molecule_paths = []
                    collecting_atoms = False
                # Add the bond path to the current molecule
                current_molecule_paths.append(path_str)
            elif is_atom:
                collecting_atoms = True  # We're now collecting atoms
                current_molecule_paths.append(path_str)
            else:
                # Non-bond/atom path, add to current molecule
                current_molecule_paths.append(path_str)
        else:
            # Path without class, add to current molecule
            current_molecule_paths.append(path_str)

    # Add the last molecule if any paths remain
    if current_molecule_paths:
        molecules.append(current_molecule_paths)

    # Set molecule rect parameters
    n_rows, n_cols = grid
    rect_width, rect_height = size

    # Process each molecule
    processed_molecules = []
    for mol_index, mol_paths in enumerate(molecules):
        # Group bond paths, add highlight paths, and wrap in a <g> element
        bond_groups = {}
        other_paths = []
        for path in mol_paths:
            class_match = re.search(r'class=[\'"]([^\'"]+)[\'"]', path)
            if class_match:
                class_attr = class_match.group(1)
                classes = class_attr.split()
                bond_classes = [cls for cls in classes if cls.startswith('bond-')]
                if bond_classes:
                    bond_class = bond_classes[0]
                    bond_index = bond_class.split('-')[1]
                    if bond_index not in bond_groups:
                        bond_groups[bond_index] = []
                    bond_groups[bond_index].append(path)
                else:
                    other_paths.append(path)
            else:
                # Path without class, add to other paths
                other_paths.append(path)
        # Build the molecule content
        molecule_content = []

        # Calculate the x position for the rect element
        x_position = (mol_index % n_cols) * rect_width
        y_position = (mol_index // n_cols) * rect_height

        # Create the rect element
        rect_element = f"<rect style='opacity:1.0;fill:#FFFFFF;stroke:none' width='{rect_width*0.99}' height='{rect_height*0.99}' x='{x_position}' y='{y_position}'> </rect>"

        # Insert the rect element into molecule_content
        molecule_content.append(rect_element)

        # Process bond groups
        for bond_index, paths in bond_groups.items():
            group_class = f'group-bond-{bond_index}'
            # Collect 'd' attributes
            d_attributes = []
            for path in paths:
                d_match = re.search(r"d=['\"](.*?)['\"]", path)
                if d_match:
                    d_attributes.append(d_match.group(1))
            # Combine 'd' attributes
            combined_d = ' '.join(d_attributes)
            # Create highlight path
            highlight_path = f'<path class="bond-highlight-path" d="{combined_d}" />'
            # Build bond group content
            bond_group_content = '\n'.join([highlight_path] + paths)
            bond_group = f'<g class="group-bond {group_class}">\n{bond_group_content}\n</g>'
            molecule_content.append(bond_group)
        # Add other paths (atoms and any non-bond paths)
        molecule_content.extend(other_paths)
        # Wrap molecule content in a <g> element
        molecule_group = f'<g class="group-molecule molecule-{mol_index}">\n' + '\n'.join(molecule_content) + '\n</g>'
        processed_molecules.append(molecule_group)

    # Now, reconstruct the SVG content
    # Remove all paths from the original SVG content
    svg_content_no_paths = path_regex.sub('', svg_content)

    # Find the insertion point before the closing </svg> tag
    insertion_point = svg_content_no_paths.rfind('</svg>')
    if insertion_point == -1:
        raise ValueError("No closing </svg> tag found.")

    # Insert the processed molecules before the closing </svg> tag
    modified_svg = svg_content_no_paths[:insertion_point] + '\n' + '\n'.join(processed_molecules) + '\n' + svg_content_no_paths[insertion_point:]

    return modified_svg


def handle_protonation(
    romol: Chem.Mol,
    smiles: str,
    residue_from_atom: dict,
    molecule: Molecule,
    ph_value: float = 7.4,
    mode: str = "local",
):
    """
    Handle protonation of a molecule and remap atom indices and residue names.
    """

    class FakeMolecule:
        mol = None

    fake_mol = FakeMolecule()

    # Protonate the molecule using Dimorphite-DL
    protonated_smiles_list = protonate_smiles(
        smiles, ph_min=ph_value, ph_max=ph_value, precision=0.0
    )
    protonated_smiles = protonated_smiles_list[0] if protonated_smiles_list else smiles

    # Protonated molecule for drawing
    protonated_romol = Chem.MolFromSmiles(protonated_smiles, sanitize=True)
    if protonated_romol is None:
        # fallback
        protonated_romol = Chem.MolFromSmiles(smiles, sanitize=True)
        if protonated_romol is None:
            raise ValueError("Failed to build protonated ROMol from SMILES")

    fake_mol.mol = protonated_romol  # Required because of __fixDihedrals method

    # Compute 2D coordinates
    if mode == "rdkit":
        rdDepictor.SetPreferCoordGen(True)
        rdDepictor.Compute2DCoords(protonated_romol, clearConfs=True)
    elif mode == "local":
        AllChem.Compute2DCoords(protonated_romol, clearConfs=True)
        Chem.AssignAtomChiralTagsFromStructure(protonated_romol)
        Molecule._Molecule__fixDihedrals(fake_mol)

    # --- mapping original romol -> protonated_romol ---

    # map: romol heavy atom index -> index in orig_noH
    orig_heavy_to_noH = {}
    h_idx = 0
    for atom in romol.GetAtoms():
        if atom.GetAtomicNum() != 1:
            orig_heavy_to_noH[atom.GetIdx()] = h_idx
            h_idx += 1

    orig_noH = Chem.RemoveHs(romol, sanitize=True)
    prot_noH = Chem.RemoveHs(protonated_romol, sanitize=True)

    match = prot_noH.GetSubstructMatch(orig_noH)
    if not match:
        raise ValueError("Could not map original molecule to protonated molecule")

    # map: index in prot_noH -> heavy atom index in protonated_romol
    prot_noH_to_heavy = {}
    h_idx = 0
    for atom in protonated_romol.GetAtoms():
        if atom.GetAtomicNum() != 1:
            prot_noH_to_heavy[h_idx] = atom.GetIdx()
            h_idx += 1

    # final map: romol heavy index -> protonated_romol heavy index
    orig_to_prot = {}
    for orig_heavy_idx, noH_idx in orig_heavy_to_noH.items():
        prot_noH_idx = match[noH_idx]
        prot_heavy_idx = prot_noH_to_heavy[prot_noH_idx]
        orig_to_prot[orig_heavy_idx] = prot_heavy_idx

    # First, heavy atoms (direct mapping)
    residue_from_atom_prot = {}
    for orig_idx, prot_idx in orig_to_prot.items():
        if orig_idx in residue_from_atom:
            residue_from_atom_prot[prot_idx] = residue_from_atom[orig_idx]

    # Then, hydrogens: assign residue of their heavy-atom neighbor
    for atom in protonated_romol.GetAtoms():
        if atom.GetAtomicNum() == 1:  # hydrogen
            neighbors = [n for n in atom.GetNeighbors() if n.GetAtomicNum() != 1]
            if not neighbors:
                continue
            heavy_idx = neighbors[0].GetIdx()
            if heavy_idx in residue_from_atom_prot:
                residue_from_atom_prot[atom.GetIdx()] = residue_from_atom_prot[heavy_idx]

    # Remap attachment indices
    attachment_idx_prot = {}
    for key, idx in molecule.attachment_idx.items():
        if isinstance(idx, (list, tuple)):
            new_list = []
            for i in idx:
                i = int(i)
                new_list.append(orig_to_prot.get(i, i))
            attachment_idx_prot[key] = new_list
        else:
            i = int(idx)
            attachment_idx_prot[key] = orig_to_prot.get(i, i)

    return protonated_smiles, protonated_romol, residue_from_atom_prot, attachment_idx_prot

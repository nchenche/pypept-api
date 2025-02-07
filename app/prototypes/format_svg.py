import re


# Insert the style block after the opening <svg> tag
style_block = '''
<style type="text/css">
.bond-highlight-path {
    stroke: black;
    stroke-width: 10px;
    stroke-linecap: round;
    stroke-opacity: 0;
    pointer-events: stroke;
    transition: stroke-opacity 0.2s;
}
.group-bond:hover .bond-highlight-path {
    stroke-opacity: 0.5;
}
</style>
'''

def format_svg(svg_content: str) -> str:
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

    # Now, process each molecule
    processed_molecules = []
    for mol_index, mol_paths in enumerate(molecules):
        # Process the molecule's paths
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
        molecule_group = f'<g class="molecule-{mol_index}">\n' + '\n'.join(molecule_content) + '\n</g>'
        processed_molecules.append(molecule_group)

    # Now, reconstruct the SVG content
    # Remove all paths from the original SVG content
    svg_content_no_paths = path_regex.sub('', svg_content)


    # Find the end of the opening <svg> tag
    svg_start_match = re.search(r'<svg[^>]*>', svg_content_no_paths)
    if svg_start_match:
        svg_start_end = svg_start_match.end()
        # Insert the style block
        svg_content_no_paths = svg_content_no_paths[:svg_start_end] + style_block + svg_content_no_paths[svg_start_end:]
    else:
        raise ValueError("No opening <svg> tag found.")

    # Reconstruct the SVG content
    # Insert the processed molecules before the closing </svg> tag
    insertion_point = svg_content_no_paths.rfind('</svg>')
    if insertion_point == -1:
        raise ValueError("No closing </svg> tag found.")

    modified_svg = svg_content_no_paths[:insertion_point] + '\n' + '\n'.join(processed_molecules) + '\n' + svg_content_no_paths[insertion_point:]

    return modified_svg




import io
from lxml import etree
import re

from app.prototypes import ROOT_PATH
from app.prototypes.data.data import SVG_CONTENT

atom_to_residue = {
  "0": "E",
  "1": "E",
  "2": "E",
  "3": "E",
  "4": "E",
  "5": "E",
  "6": "E",
  "7": "E",
  "8": "E",
  "9": "A",
  "10": "A",
  "11": "A",
  "12": "A",
  "13": "A",
  "14": "A"
}

# clean data
clean_svg = io.BytesIO(bytes(SVG_CONTENT.lstrip().encode('iso-8859-1')))

# Compile a regex to find atom indices in a class string, e.g. "atom-0"
atom_re = re.compile(r'atom-(\d+)')

# Parse the SVG file.
parser = etree.XMLParser(remove_blank_text=True)
tree = etree.parse(clean_svg, parser)
root = tree.getroot()

# Define a namespace map if needed (here our SVG elements are in the SVG namespace)
ns = {'svg': 'http://www.w3.org/2000/svg'}

# For each residue (e.g., "A", "E", etc.) we create a new <g> element.
residue_groups = {}

# Iterate over all <path> elements.
# (If your SVG is flat, they will be direct children of the root.)
for path in root.xpath(".//svg:path", namespaces=ns):
    class_attr = path.get("class")
    if not class_attr:
        continue

    # Look for atom indices in the class attribute.
    atoms_found = atom_re.findall(class_attr)
    if not atoms_found:
        continue

    # Decide which residue this element belongs to.
    # For an atom path, there should be one atom index;
    # for a bond path, there may be two. We group the element only if all
    # the atom indices belong to the same residue.
    residues = { atom_to_residue.get(atom_idx, "unknown") for atom_idx in atoms_found }
    
    # Only if all atoms belong to the same residue do we group this element.
    if len(residues) == 1:
        residue = residues.pop()
        # Create the group element for this residue if needed.
        if residue not in residue_groups:
            g = etree.Element("g")
            g.set("class", f"residue-{residue}")
            residue_groups[residue] = g
            # Append the new group to the root. (You may decide to insert it in a specific place.)
            root.append(g)
        # Remove the path from its current parent and add it to the residue group.
        parent = path.getparent()
        parent.remove(path)
        residue_groups[residue].append(path)
    else:
        # For bonds connecting different residues, you might want to leave them at the top level
        # or handle them separately (for example, add a data attribute indicating multiple residues).
        # Here, we leave them ungrouped.
        continue


output = ROOT_PATH / "tmp" / "output.svg"

tree.write(output, pretty_print=True, xml_declaration=True, encoding="utf-8")



if __name__ == "__main__":

    from app.prototypes import ROOT_PATH
    outpath = ROOT_PATH / "tmp"

    with open(outpath / 'mol_fragments.svg') as fp:
        svg_content = fp.read()

    modified_svg = format_svg(svg_content=svg_content)

    # Save the modified SVG to a new file
    with open(outpath / 'mol_fragments_mod.svg', 'w', encoding='utf-8') as fp:
        fp.write(modified_svg)
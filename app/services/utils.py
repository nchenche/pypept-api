import io
from lxml import etree
import re


def modify_svg(svg_content: str, atom_to_residue: dict):

    # Strip leading whitespace to avoid issues with the XML declaration
    clean_svg = io.BytesIO(bytes(svg_content.lstrip().encode('iso-8859-1')))
    
    # Parse the SVG from a bytes stream
    parser = etree.XMLParser(remove_blank_text=True)
    tree = etree.parse(clean_svg, parser)
    root = tree.getroot()

    # Compile a regex to find atom indices in a class string, e.g. "atom-0"
    atom_re = re.compile(r'atom-(\d+)')

    # Define a namespace map if needed (here our SVG elements are in the SVG namespace)
    ns = {'svg': 'http://www.w3.org/2000/svg'}

    # For each residue (e.g., "A", "E", etc.) we create a new <g> element.
    residue_groups = {}

    # Iterate over all <path> elements.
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
        residues = { atom_to_residue.get(int(atom_idx), "unknown") for atom_idx in atoms_found }
        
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

    # Write the modified tree to a BytesIO buffer
    output_buffer = io.BytesIO()
    tree.write(output_buffer, pretty_print=True, xml_declaration=True, encoding="utf-8")
    
    # Retrieve the string (decode the bytes to a Unicode string)
    modified_svg = output_buffer.getvalue().decode("utf-8")
    return modified_svg
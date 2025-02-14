import io
from lxml import etree
import re


def modify_svg(svg_content: str, atom_to_residue: dict, all_attachment_atom_indices: dict) -> str:
    import io
    from lxml import etree
    import re

    # Strip leading whitespace and encode to bytes.
    clean_svg = io.BytesIO(svg_content.lstrip().encode('iso-8859-1'))
    
    # Parse the SVG from the bytes stream.
    parser = etree.XMLParser(remove_blank_text=True)
    tree = etree.parse(clean_svg, parser)
    root = tree.getroot()

    # Compile a regex to find atom indices in a class string, e.g. "atom-5".
    atom_re = re.compile(r'^atom-(\d+)')

    # Define the namespace map.
    ns = {'svg': 'http://www.w3.org/2000/svg'}

    # Grouping the elements by residue.
    residue_groups = {}
    for path in root.xpath(".//svg:path", namespaces=ns):
        class_attr = path.get("class")
        if not class_attr:
            continue

        atoms_found = atom_re.findall(class_attr)
        if not atoms_found:
            continue


        # If any atom index in this path is in all_attachment_atom_indices, append "r-group"
        if any(int(idx) in all_attachment_atom_indices.keys() for idx in atoms_found):
            if "r-group" not in class_attr:
                atom_idx = atoms_found[0]
                parent_residue = atom_to_residue.get(int(atom_idx), "unknown")
                rgroup_idx = all_attachment_atom_indices.get(int(atom_idx), "unknown")
                class_attr += f" r-group {parent_residue}_{rgroup_idx}"
                path.set("class", class_attr)

        # Determine the residue by mapping each atom index via atom_to_residue.
        residues = { atom_to_residue.get(int(atom_idx), "unknown") for atom_idx in atoms_found }
        
        # Only group if all atom indices in the path belong to the same residue.
        if len(residues) == 1:
            residue = residues.pop()
            if residue not in residue_groups:
                g = etree.Element("g")
                g.set("class", f"residue-{residue}")
                residue_groups[residue] = g
                # Append the new residue group to the root.
                root.append(g)
            parent = path.getparent()
            parent.remove(path)
            residue_groups[residue].append(path)
        else:
            # For bonds connecting different residues, leave them ungrouped.
            continue

    # For each residue group, create subgroups for r-group atom paths, grouped by atom class.
    for residue, group in residue_groups.items():
        # Dictionary: key is atom class (e.g., "atom-8"), value is list of child paths.
        atom_groups = {}
        # Use list() to avoid modifying the collection during iteration.
        for child in list(group):
            if child.tag.endswith("path"):
                c = child.get("class") or ""
                print(f'child class: {c}')
                # Consider only paths that have "r-group" and "atom-" but not "bond-"
                if "r-group" in c and "atom-" in c and "bond-" not in c:
                    atom_groups.setdefault(c, []).append(child)
                    group.remove(child)
                    # m = re.search(r'(atom-\d+)', c)
                    # if m:
                    #     atom_class = m.group(1)
                    #     atom_groups.setdefault(atom_class, []).append(child)
                    #     group.remove(child)
        # For each unique atom class, create a subgroup.
        for atom_class, children in atom_groups.items():
            subgroup = etree.Element("g")
            # Set the subgroup's classes to "r-group" and the specific atom class.
            subgroup.set("class", f"r-group {atom_class}")
            for child in children:
                subgroup.append(child)
            group.append(subgroup)

    # Write the modified tree to a BytesIO buffer.
    output_buffer = io.BytesIO()
    tree.write(output_buffer, pretty_print=True, xml_declaration=True, encoding="utf-8")
    
    # Decode and return the modified SVG string.
    modified_svg = output_buffer.getvalue().decode("utf-8")
    return modified_svg

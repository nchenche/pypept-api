from __future__ import annotations

from collections import defaultdict
from itertools import product
from typing import Dict, Iterable, List, Tuple
import re

from rdkit import Chem
from rdkit.Chem import rdDepictor


def annotate_dummy_atoms(smiles: str):  
    if not smiles:
        raise ValueError("Invalid SMILES string.")

    # Convert SMILES to an RDKit molecule object
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("Error converting SMILES to Chem.Mol object.")

    # Identify the dummy atoms (atomic number 0 represents dummy atoms in RDKit)
    dummy_atom_indices = [atom.GetIdx() for atom in mol.GetAtoms() if atom.GetAtomicNum() == 0]

    if len(dummy_atom_indices) > 4:
        raise ValueError(f"Unexpected number of dummy atoms created: {len(dummy_atom_indices)}. No more than 4 are expected.")

    # Assign R group labels to each dummy atom
    r_groups_dict = {}
    for i, atom_idx in enumerate(dummy_atom_indices, start=1):
        atom = mol.GetAtomWithIdx(atom_idx)
        r_group_label = f'R{i}'  # e.g., R1, R2, etc.

        # Modify the atom's properties to reflect the R-group label
        atom.SetAtomicNum(0)  # Atomic number 0 is used to indicate dummy atoms
        atom.SetIsotope(i)  # Use isotope to give a unique number (e.g., R1, R2)
        atom.SetProp('atomLabel', r_group_label)

        r_groups_dict[r_group_label] = {
            "label": r_group_label,
            "group_idx": atom_idx,
            "attachment_idx": atom.GetNeighbors()[0].GetIdx()
        }        
        atom.SetProp('_displayLabel', r_group_label)  # This will be used when generating SVGs

    result = {'modified_mol': mol, 'r_groups': r_groups_dict}
    
    return result


_LEAVING_GROUP_CAPS: dict[str, dict] = {
    # Replace the dummy atom with an atom that represents the leaving group.
    # Important: we do NOT remove atoms (even for H). Removing shifts indices,
    # which breaks the frontend "atom idx" contract.
    "H": {"atomic_num": 1, "formal_charge": 0, "no_implicit": True},
    "OH": {"atomic_num": 8, "formal_charge": 0, "no_implicit": False},
    "NH2": {"atomic_num": 7, "formal_charge": 0, "no_implicit": False},
    "SH": {"atomic_num": 16, "formal_charge": 0, "no_implicit": False},
}


def _iter_rgroup_atoms(group_idx: List, leaving_idx: List) -> Iterable[tuple[int, str]]:
    """Yield (dummy_atom_idx, leaving_group) pairs for defined R-groups."""
    for atom_idx, leaving in zip(group_idx, leaving_idx):
        if atom_idx is None or leaving is None:
            continue
        leaving_str = str(leaving)
        if leaving_str == "None" or leaving_str == "":
            continue
        yield int(atom_idx), leaving_str


def cap_dummy_mol(mol: Chem.Mol, *, group_idx: List, leaving_idx: List) -> Chem.Mol:
    """Return a *capped* molecule by replacing R# dummy atoms with leaving groups.

    This preserves atom indices 1:1 with the input mol (critical for UI atom-indexing).
    """
    rw = Chem.RWMol(mol)
    for dummy_atom_idx, leaving in _iter_rgroup_atoms(group_idx, leaving_idx):
        cap = _LEAVING_GROUP_CAPS.get(leaving)
        if cap is None:
            raise ValueError(f"Unsupported leaving group: {leaving}")

        new_atom = Chem.Atom(int(cap["atomic_num"]))
        new_atom.SetFormalCharge(int(cap.get("formal_charge", 0)))
        if cap.get("no_implicit"):
            new_atom.SetNoImplicit(True)
        rw.ReplaceAtom(dummy_atom_idx, new_atom)

    capped = rw.GetMol()
    Chem.SanitizeMol(capped)
    return capped


def _prepare_2d_and_wedges(mol: Chem.Mol) -> None:
    """Compute 2D coords and set wedge bond directions from chiral tags."""
    try:
        rdDepictor.SetPreferCoordGen(True)
    except Exception:
        pass

    # Ensure fresh 2D coords for deterministic wedge assignment.
    rdDepictor.Compute2DCoords(mol, clearConfs=True)
    try:
        rdDepictor.NormalizeDepiction(mol)
    except Exception:
        pass

    # IMPORTANT: cleanIt=True can clear atom chiral tags; we want to preserve
    # any chiral tags we intentionally set (e.g. from user-selected CIP).
    Chem.AssignStereochemistry(mol, cleanIt=False, force=True)
    try:
        Chem.WedgeMolBonds(mol, mol.GetConformer())
    except Exception:
        # Wedge generation is a depiction detail; don't fail the pipeline for it.
        pass


def analyze_stereocenters(smiles: str, data: Dict) -> dict:
    """Build dummy + capped mols, return chiral centers on the capped mol.

    Atom indices returned are those of the dummy/capped mol (identical indices).
    """
    leaving_groups = extract_groups(data=data)
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("Invalid SMILES string")
    mol = reorder_atoms(mol=mol)
    atom_idx_mapping = map_group_indices(mol=mol)
    r_group_idx, attachment_idx, leaving_group_idx = generate_group_matrices(
        mol=mol,
        groups=leaving_groups,
        mapping=atom_idx_mapping,
    )

    capped = cap_dummy_mol(mol, group_idx=r_group_idx, leaving_idx=leaving_group_idx)
    Chem.AssignStereochemistry(capped, cleanIt=True, force=True)
    centers = Chem.FindMolChiralCenters(capped, includeUnassigned=True)
    centers_sorted = sorted(
        [{"atom_idx": int(idx), "cip": str(cip)} for idx, cip in centers],
        key=lambda d: d["atom_idx"],
    )

    return {
        "dummy_mol": mol,
        "capped_mol": capped,
        "centers": centers_sorted,
        "group_idx": r_group_idx,
        "attachment_idx": attachment_idx,
        "leaving_idx": leaving_group_idx,
    }


def _apply_target_cip_to_dummy_mol(
    mol: Chem.Mol,
    *,
    group_idx: List,
    leaving_idx: List,
    target_cip: dict[int, str],
) -> Chem.Mol:
    """Return a copy of mol with chiral tags chosen to satisfy target CIP on the capped mol."""
    # Filter/normalize targets.
    norm_targets: dict[int, str] = {}
    for k, v in target_cip.items():
        idx = int(k)
        val = str(v).upper().strip()
        if val not in {"R", "S"}:
            continue
        if idx < 0 or idx >= mol.GetNumAtoms():
            continue
        norm_targets[idx] = val

    if not norm_targets:
        return Chem.Mol(mol)

    target_indices = sorted(norm_targets)
    tags = [Chem.CHI_TETRAHEDRAL_CW, Chem.CHI_TETRAHEDRAL_CCW]

    found = None
    for combo in product(tags, repeat=len(target_indices)):
        trial = Chem.Mol(mol)
        for atom_idx, tag in zip(target_indices, combo):
            trial.GetAtomWithIdx(atom_idx).SetChiralTag(tag)

        capped = cap_dummy_mol(trial, group_idx=group_idx, leaving_idx=leaving_idx)
        Chem.AssignStereochemistry(capped, cleanIt=True, force=True)
        cip_now = dict(Chem.FindMolChiralCenters(capped, includeUnassigned=True))

        if all(cip_now.get(i) == norm_targets[i] for i in target_indices):
            found = trial
            break

    if found is None:
        raise ValueError("Could not satisfy requested stereochemistry")
    return found


def preview_stereocenters(smiles: str, data: Dict, *, target_cip: dict[int, str] | None = None) -> dict:
    """Like analyze_stereocenters, but applies target CIP first and returns updated SVG-ready mols."""
    analysis = analyze_stereocenters(smiles=smiles, data=data)
    mol: Chem.Mol = analysis["dummy_mol"]
    group_idx = analysis["group_idx"]
    leaving_idx = analysis["leaving_idx"]

    if target_cip:
        mol = _apply_target_cip_to_dummy_mol(
            mol,
            group_idx=group_idx,
            leaving_idx=leaving_idx,
            target_cip=target_cip,
        )

    capped = cap_dummy_mol(mol, group_idx=group_idx, leaving_idx=leaving_idx)
    Chem.AssignStereochemistry(capped, cleanIt=True, force=True)
    centers = Chem.FindMolChiralCenters(capped, includeUnassigned=True)
    centers_sorted = sorted(
        [{"atom_idx": int(idx), "cip": str(cip)} for idx, cip in centers],
        key=lambda d: d["atom_idx"],
    )

    return {"dummy_mol": mol, "capped_mol": capped, "centers": centers_sorted}


def apply_stereocenters(smiles: str, data: Dict, *, target_cip: dict[int, str]) -> str:
    """Apply user-selected CIP labels (R/S) and return the final dummy molblock.

    Strategy: choose chiral tags on the *dummy* mol such that, after capping,
    the capped mol's CIP labels match target_cip.
    """
    analysis = analyze_stereocenters(smiles=smiles, data=data)
    mol: Chem.Mol = analysis["dummy_mol"]
    group_idx = analysis["group_idx"]
    leaving_idx = analysis["leaving_idx"]

    mol = _apply_target_cip_to_dummy_mol(
        mol,
        group_idx=group_idx,
        leaving_idx=leaving_idx,
        target_cip=target_cip,
    )

    # Ensure wedge bond stereo column is set.
    _prepare_2d_and_wedges(mol)

    # Recompute mapping/matrices for molblock tags (must match current atom order).
    leaving_groups = extract_groups(data=data)
    atom_idx_mapping = map_group_indices(mol=mol)
    r_group_idx, attachment_idx, leaving_group_idx = generate_group_matrices(
        mol=mol,
        groups=leaving_groups,
        mapping=atom_idx_mapping,
    )

    molblock = set_molblock(
        mol=mol,
        leaving_groups=leaving_groups,
        mapping=atom_idx_mapping,
        data=data,
        leaving_idx=leaving_group_idx,
        group_idx=r_group_idx,
        attachment_idx=attachment_idx,
    )

    # NOTE: Intentional compatibility hack.
    # Some downstream tooling (a tier program used in the app) appears to interpret
    # MDL V2000 wedge stereo flags inverted. To compensate, we forcibly flip every
    # bond's V2000 "stereo" column value 1 <-> 6 within the CTAB bond block.
    #
    # This does *not* change the internal RDKit stereochemistry we computed on the
    # capped structure (our source of truth); it only changes the serialized
    # molblock bond stereo column.
    # molblock = _force_invert_v2000_wedge_stereo(molblock)

    return molblock


def _force_invert_v2000_wedge_stereo(molblock: str) -> str:
    """Force-invert V2000 wedge stereo flags (1 <-> 6) for *all* CTAB bonds.

    This intentionally edits only the V2000 CTAB bond block (the fixed-count
    region after the atom block). It does not touch SD tags.

    This is a serialization-layer compatibility hack for downstream tooling.
    """

    lines = molblock.splitlines()
    if len(lines) < 4:
        return molblock

    # Locate the V2000 counts line and compute bond block range.
    # Don't assume it is always the 4th line; molblocks can have variable header
    # lines depending on source.
    counts_idx: int | None = None
    n_atoms: int | None = None
    n_bonds: int | None = None
    for idx in range(min(len(lines), 50)):
        if "V2000" not in lines[idx]:
            continue
        parts = lines[idx].split()
        if len(parts) < 2:
            continue
        if not (parts[0].lstrip("+-").isdigit() and parts[1].lstrip("+-").isdigit()):
            continue
        counts_idx = idx
        n_atoms = int(parts[0])
        n_bonds = int(parts[1])
        break

    if counts_idx is None or n_atoms is None or n_bonds is None:
        return molblock

    bond_start = counts_idx + 1 + n_atoms
    bond_end = bond_start + n_bonds  # exclusive
    if bond_start < 0 or bond_end > len(lines):
        return molblock

    def _is_int_token(tok: str) -> bool:
        return tok.lstrip("+-").isdigit()

    changed = False
    for i in range(bond_start, bond_end):
        parts = lines[i].split()
        if len(parts) < 4:
            continue
        if not (_is_int_token(parts[0]) and _is_int_token(parts[1]) and _is_int_token(parts[2]) and _is_int_token(parts[3])):
            continue

        stereo = int(parts[3])
        if stereo not in {1, 6}:
            continue

        new_stereo = 6 if stereo == 1 else 1
        parts[3] = str(new_stereo)
        changed = True

        # Reformat as fixed-width V2000 bond line fields (width 3 each).
        # Preserve any additional integer fields if present.
        out = f"{int(parts[0]):>3}{int(parts[1]):>3}{int(parts[2]):>3}{int(parts[3]):>3}"
        for extra in parts[4:]:
            if _is_int_token(extra):
                out += f"{int(extra):>3}"
            else:
                out += f"{extra:>3}"
        lines[i] = out

    if not changed:
        return molblock
    return "\n".join(lines) + ("\n" if molblock.endswith("\n") else "")


def _force_invert_v2000_bond_stereo_for_bond(molblock: str, *, a1: int, a2: int, bond_type: int = 1) -> str:
    """Backwards-compatible wrapper (kept for older tests/callers).

    Historically we inverted a single bond line; we now invert all wedge stereo
    flags in the bond block.
    """

    return _force_invert_v2000_wedge_stereo(molblock)


def get_molblock(smiles: str, data: Dict):
    """
    
    {
    "data": {
        "name": "Alanine",
        "symbol": "A",
        "naturalAnalog": "A",
        "pdb": "ALA",
        "selectType": "aminoAcid",
        "selectSubType": "natural",
        "groupLabel_2": "r1",
        "groupLeaving_2": "OH"
        }
    }

    Args:
        smiles (str): _description_
        data (Dict): _description_
    """
    leaving_groups = extract_groups(data=data)
    atom_idx_mapping = {}

    # Generate the molecule from the SMILES string
    mol = Chem.MolFromSmiles(smiles)
    mol = reorder_atoms(mol=mol)

    # Populate wedge bond stereo in the molblock when stereo is defined.
    _prepare_2d_and_wedges(mol)

    # Get mapping of group indices
    ## indices refer to the imput smiles which is hydrogenated; mol in not hydrogenated, so a group atom mapping is required 
    atom_idx_mapping = map_group_indices(mol=mol)

    # Generate group 'matrices'
    r_group_idx, attachment_idx, leaving_group_idx = generate_group_matrices(
        mol=mol,
        groups=leaving_groups, 
        mapping=atom_idx_mapping
    )

    molblock = set_molblock(
        mol=mol,
        leaving_groups=leaving_groups,
        mapping=atom_idx_mapping,
        data=data,
        leaving_idx=leaving_group_idx,
        group_idx=r_group_idx,
        attachment_idx=attachment_idx
    )

    return molblock


def extract_groups(data):
    # Compile a regex pattern to match keys like 'groupLabel_x' or 'groupLeaving_x'
    group_pattern = re.compile(r'group(Label|Leaving)_(\*|\d+)')
    
    # Use defaultdict to automatically handle missing keys
    groups = defaultdict(dict)
    
    for key, value in data.items():
        match = group_pattern.match(key)
        if match:
            kind, x = match.groups()
            
            # Handle the special case where x is '*'
            x_int = 0 if x == '*' else int(x)
            
            if kind == 'Label':
                # Convert groupLabel_x value to int, default to 0 if conversion fails
                groups[x_int]['label'] = int(value) if value.isdigit() else 0
            elif kind == 'Leaving':
                # Assign the groupLeaving_x value directly
                groups[x_int]['leaving'] = value
    
    # Compile the final list of tuples
    result = []
    for x, group in sorted(groups.items()):
        label = group.get('label', 0)       # Default to 0 if not present
        leaving = group.get('leaving', '')  # Default to empty string if not present
        result.append((x, label, leaving))
    
    return result


def reorder_atoms(mol: Chem.Mol) -> Chem.Mol:
    order = list(range(mol.GetNumAtoms()))
    indices = []
    for atom_val in mol.GetAtoms():
        if atom_val.GetAtomicNum() == 0:
            indices.append(atom_val.GetIdx())
            order.remove(atom_val.GetIdx())
    for idx in indices:
        order.append(idx)

    # Renumber the atoms
    mol = Chem.RenumberAtoms(mol, newOrder=order)

    return mol


def map_group_indices(mol: Chem.Mol) -> Dict:
    """Map indices of leaving groups (isotope) from smiles with hydrogen to 
    the same smiles with non-added hydrogens

    Args:
        mol (Chem.Mol): RDkit Chem.Mol instance

    Returns:
        Dict: Dictionary with H mol indices as keys and non-H mol indices as values
    """    
    atom_idx_mapping = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 0:
            continue
        atom_idx_mapping[atom.GetIsotope()] = atom.GetIdx()
    
    return atom_idx_mapping


def generate_group_matrices(mol: Chem.Mol, groups: List[Tuple], mapping: Dict) -> Tuple[Dict]:
    r_group_idx = [None, None, None, None]
    attachment_idx = [None, None, None, None]
    leaving_group_idx = [None, None, None, None]

    for idx, label, group in groups:
        atom = mol.GetAtomWithIdx(mapping[idx])
        root_atom = atom.GetNeighbors()[0]

        attachment_idx[label - 1] = root_atom.GetIdx()
        r_group_idx[label - 1] = mapping[idx]
        leaving_group_idx[label - 1] = group
        # atom.SetIsotope(idx)
        # atom.SetProp('atomLabel', f"R#")  # Assign R-group label

    return r_group_idx, attachment_idx, leaving_group_idx


def format_m_rgp_from_index_list(r_group_idx):
    """
    Generate a properly spaced M  RGP line from a list of atom indices.

    Args:
        r_group_idx (list of int or None): Each position corresponds to an R-group label (1-based).
                                           Value is the atom index (0-based), or None if not present.

                                           Examples:
                                           [6, 8, 7, None] -> atom indices 5, 7, 6
                                           [10, 9, None, None] -> atom indices 9, 8
                                           [6, 7, None, None] -> atom indices 5, 6

    Returns:
        str: Properly formatted M  RGP line.

    Example:
        >>> format_m_rgp_from_index_list([6, 8, 11, None])
        'M  RGP  3   7   1   9   2  12   3'

    """
    # Prepare (atom_idx, rgroup_num) pairs with 1-based indices
    rgroup_pairs = [
        (atom_idx + 1, i + 1)
        for i, atom_idx in enumerate(r_group_idx)
        if atom_idx is not None
    ]

    count = len(rgroup_pairs)
    # Header: fixed-width prefix + right-aligned count in 3 spaces
    header = f"M  RGP{count:>3}"

    # Body: each atom/rgroup pair in two 5-character right-aligned fields
    body = ''.join(f"{atom:>4}{rnum:>4}" for atom, rnum in rgroup_pairs)

    return header + body


def set_molblock(
        mol: Chem.Mol,
        leaving_groups: List[Tuple],
        mapping: Dict,
        data: Dict,
        leaving_idx: List,
        group_idx: List,
        attachment_idx: List
    ) -> str:    

    # rgp_line = format_m_rgp(rgroup_pairs)
    rgp_line = format_m_rgp_from_index_list(group_idx)


    # Add additional molecular properties
    mol.SetProp('m_name', data.get('name', ''))
    mol.SetProp('symbol', data.get('symbol', ''))
    mol.SetProp('m_abbr', data.get('symbol', ''))
    mol.SetProp('m_type', data.get('selectType', ''))
    mol.SetProp('m_subtype', data.get('selectSubType', ''))
    mol.SetProp('m_Rgroups', ','.join(map(str, leaving_idx)))
    mol.SetProp('m_RgroupIdx', ','.join(map(str, group_idx)))
    mol.SetProp('m_attachmentPointIdx', ','.join(map(str, attachment_idx)))
    mol.SetProp('natAnalog', data.get('naturalAnalog', ''))
    mol.SetProp('pdbName', data.get('pdb', ''))

    # Get mol block string
    mol_block = Chem.MolToMolBlock(mol)

    # Replace the M  ISO line with M  RGP line
    lines = mol_block.split('\n')
    for i, line in enumerate(lines):
        if " R " in line:
            lines[i] = line.replace(" R ", " R#")

        if line.startswith('M  ISO'):
            lines[i] = rgp_line

            # Parse the RGP line to determine which atoms to label with 'V' lines
            rgp_tokens = rgp_line.split()
            num_r_groups = int(rgp_tokens[2])
            
            for j in range(num_r_groups):
                atom_index = rgp_tokens[3 + j * 2]  # Extract atom index
                lines.insert(i + j + 1, f'V    {atom_index} *')
            break

    mol_block = '\n'.join(lines)

    # Retrieve all properties set on the molecule
    properties = mol.GetPropNames()

    # Append the properties to the MOL block in SDF format
    mol_block += "\n"
    for prop in properties:
        prop_value = mol.GetProp(prop)
        mol_block += f">  <{prop}>\n{prop_value}\n\n"    
    mol_block += "$$$$\n"  # Add the SDF end delimiter

    return mol_block


# ---------------------------------------------------------------------------
# Molecule classification (used by the monomer-creation wizard "Fill fields")
# ---------------------------------------------------------------------------

# SMARTS for a generic amino-acid backbone:
#   nitrogen – sp3 carbon – carbonyl carbon – oxygen (OH / O⁻ / dummy)
_AA_SMARTS = "[#7]-[C;X4]-C(=O)[O,#0]"
_AA_PATTERN = Chem.MolFromSmarts(_AA_SMARTS)

# Sub-patterns to locate N-ter and C-ter dummy atoms:
#   N-ter: dummy–N–Cα–C(=O)   → match[0] is the dummy
#   C-ter: Cα–C(=O)–dummy     → match[-1] is the dummy
_NTER_SMARTS = "[#0]-[#7]-[C;X4]-C(=O)"
_CTER_SMARTS = "[C;X4]-C(=O)-[#0]"
_NTER_PATTERN = Chem.MolFromSmarts(_NTER_SMARTS)
_CTER_PATTERN = Chem.MolFromSmarts(_CTER_SMARTS)


def _detect_rgroup_hints(mol: Chem.Mol) -> list[dict] | None:
    """For amino-acid-like molecules with numbered dummy atoms, return
    pre-assignment hints for R-groups (N-ter → H, C-ter → OH).

    Returns a list of dicts like:
        [
            {"isotope": 11, "label": 1, "leaving": "H",  "terminus": "nter"},
            {"isotope": 5,  "label": 2, "leaving": "OH", "terminus": "cter"},
        ]
    or ``None`` when the heuristic cannot determine both ends.
    """
    nter_match = mol.GetSubstructMatch(_NTER_PATTERN) if _NTER_PATTERN else ()
    cter_match = mol.GetSubstructMatch(_CTER_PATTERN) if _CTER_PATTERN else ()

    hints: list[dict] = []

    if nter_match:
        nter_dummy_idx = nter_match[0]
        nter_atom = mol.GetAtomWithIdx(nter_dummy_idx)
        iso = nter_atom.GetIsotope()
        if iso:  # isotope > 0 means a numbered dummy
            hints.append({
                "isotope": iso,
                "label": 1,
                "leaving": "H",
                "terminus": "nter",
            })

    if cter_match:
        cter_dummy_idx = cter_match[-1]
        cter_atom = mol.GetAtomWithIdx(cter_dummy_idx)
        iso = cter_atom.GetIsotope()
        if iso:
            hints.append({
                "isotope": iso,
                "label": 2,
                "leaving": "OH",
                "terminus": "cter",
            })

    return hints if hints else None


def classify_molecule(smiles: str) -> dict:
    """Classify a molecule from its SMILES string.

    Returns a dict with keys:
        is_amino_acid   – bool
        dummy_atom_count – int
        is_cap           – bool
        type             – "aa" | "cap" | "other"
        details          – dict with extra info (e.g. matched SMARTS)
    """
    if not smiles:
        raise ValueError("SMILES string is required.")

    mol = Chem.MolFromSmiles(smiles, sanitize=True)
    if mol is None:
        raise ValueError("Ensure your SMILES is valid.")

    # --- dummy atom count (atomic number 0) ---
    dummy_atom_count = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 0)

    # --- amino-acid detection ---
    is_amino_acid = mol.HasSubstructMatch(_AA_PATTERN) if _AA_PATTERN else False

    # --- cap detection ---
    is_cap = dummy_atom_count == 1

    # --- type derivation (cap takes precedence over aa) ---
    if is_cap:
        mol_type = "cap"
    elif is_amino_acid:
        mol_type = "aa"
    else:
        mol_type = "other"

    # --- R-group pre-assignment for amino acids ---
    rgroup_hints = None
    form_prefill = None
    if is_amino_acid:
        rgroup_hints = _detect_rgroup_hints(mol)
        if rgroup_hints:
            # Build form_prefill dict matching the frontend keys:
            #   groupLabel_<isotope>: "<label>"
            #   groupLeaving_<isotope>: "<leaving>"
            form_prefill = {}
            for h in rgroup_hints:
                iso = h["isotope"]
                form_prefill[f"groupLabel_{iso}"] = str(h["label"])
                form_prefill[f"groupLeaving_{iso}"] = h["leaving"]

    return {
        "is_amino_acid": is_amino_acid,
        "dummy_atom_count": dummy_atom_count,
        "is_cap": is_cap,
        "type": mol_type,
        "details": {
            "matched_smarts": _AA_SMARTS if is_amino_acid else None,
        },
        "rgroup_hints": rgroup_hints,
        "form_prefill": form_prefill,
    }


if __name__ == "__main__":
    # do nothing
    pass

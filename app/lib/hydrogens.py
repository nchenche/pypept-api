"""Hydrogen preparation and output layout shared by the 3D paths.

``prepare_hydrogens`` runs before embedding (protonation, explicit H, PDB names of the H);
``finalize_output_mol`` runs on the embedded molecule before the outputs are written (optional H
removal, one contiguous block of atoms per residue, amide NH2 H numbered 1-2, unique and PDB-aligned
atom names).
"""

import re
from collections import defaultdict
from typing import Any, Callable, Dict, List, Optional, Tuple

from pypeptdb.core.conformer import Conformer
from pypeptdb.log import get_logger
from rdkit import Chem

from app.lib.molecules import protonate_romol_for_ph

logger = get_logger(__name__)


def prepare_hydrogens(
    rd_mol: Chem.Mol,
    *,
    is_protonated: bool,
    ph_value: float = 7.4,
    add_hs: bool = True,
    progress_callback: Optional[Callable[[Dict[str, Any]], None]] = None,
) -> Tuple[Chem.Mol, List[Dict[str, Any]]]:
    """Protonate ``rd_mol`` at ``ph_value`` when asked, then add explicit H and name them.

    A protonation failure keeps the neutral molecule and returns a ``protonation_failed``
    warning instead of raising. With ``add_hs=False`` the caller adds (and names) the H itself.

    Returns ``(mol, warnings)``.
    """
    warnings: List[Dict[str, Any]] = []
    if is_protonated:
        logger.info(f"Protonating ROMol at pH {ph_value} before conformer generation")
        if progress_callback is not None:
            progress_callback({"stage": "protonation", "message": f"Protonating molecule at pH {ph_value}"})
        try:
            rd_mol, protonated_smiles = protonate_romol_for_ph(rd_mol, ph_value=ph_value)
            logger.info(f"Protonated SMILES: {protonated_smiles}")
        except Exception as exc:  # noqa: BLE001 - fall back to the neutral molecule, reported below
            logger.warning(f"Protonation failed ({exc}); falling back to the neutral molecule.")
            warnings.append({
                "code": "protonation_failed",
                "ph_value": ph_value,
                "message": f"Protonation at pH {ph_value} failed; the neutral molecule was used ({exc}).",
            })

    if add_hs:
        rd_mol = Chem.AddHs(rd_mol)
        Conformer.fix_hydrogen_atom_names(rd_mol)
    return rd_mol, warnings


ResidueKey = Tuple[str, int, str, str]

# Heavy-atom rank inside a residue: backbone names first, other atoms in monomer order, OXT last.
_HEAVY_RANK = {"N": 0, "CA": 1, "C": 2, "O": 3}
_OTHER_RANK = 4
_OXT_RANK = 5

# Side-chain heavy-atom names: element + Greek-letter code (pypeptdb `greekify`) + optional branch digit.
_GREEK_NITROGEN = re.compile(r"^N([ABGDEZHTIKLMNXOPRS])(\d?)$")


def _info_key(info) -> ResidueKey:
    return (info.GetChainId(), info.GetResidueNumber(), info.GetInsertionCode(), info.GetResidueName())


def _heavy_parent(atom) -> Optional[int]:
    for nbr in atom.GetNeighbors():
        if nbr.GetAtomicNum() != 1:
            return nbr.GetIdx()
    return None


def _residue_keys(mol: Chem.Mol) -> Tuple[List[Optional[ResidueKey]], Dict[int, Optional[int]]]:
    """Residue of each atom (a hydrogen belongs to its heavy neighbour) and the H -> parent map."""
    keys: List[Optional[ResidueKey]] = [None] * mol.GetNumAtoms()
    parents: Dict[int, Optional[int]] = {}
    for atom in mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        if atom.GetAtomicNum() != 1 and info is not None:
            keys[atom.GetIdx()] = _info_key(info)
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 1:
            continue
        parent = _heavy_parent(atom)
        parents[atom.GetIdx()] = parent
        if parent is not None:
            keys[atom.GetIdx()] = keys[parent]
        elif atom.GetPDBResidueInfo() is not None:
            keys[atom.GetIdx()] = _info_key(atom.GetPDBResidueInfo())
    return keys, parents


def _heavy_rank(atom) -> int:
    name = atom.GetPDBResidueInfo().GetName().strip()
    if name == "OXT":
        return _OXT_RANK
    return _HEAVY_RANK.get(name, _OTHER_RANK)


def order_atoms_by_residue(mol: Chem.Mol) -> Chem.Mol:
    """Renumber ``mol`` so that each residue is one contiguous block of atoms.

    Residues follow the chain order of first appearance, then residue number and insertion code.
    Inside a residue: heavy atoms named ``N``, ``CA``, ``C``, ``O`` first, the other heavy atoms in
    their current (monomer) order, ``OXT`` last, then the hydrogens in the order of their heavy atom.
    Residues with generic atom names (``C1 N2 ...``) therefore keep their monomer order. Atoms
    without residue information go to the end in their current order.
    """
    keys, parents = _residue_keys(mol)
    chain_rank: Dict[str, int] = {}
    first_seen: Dict[ResidueKey, int] = {}
    members: Dict[ResidueKey, List[int]] = defaultdict(list)
    orphans: List[int] = []
    for idx, key in enumerate(keys):
        if key is None:
            orphans.append(idx)
            continue
        chain_rank.setdefault(key[0], len(chain_rank))
        first_seen.setdefault(key, idx)
        members[key].append(idx)

    residues = sorted(members, key=lambda k: (chain_rank[k[0]], k[1], k[2], first_seen[k]))
    order: List[int] = []
    for key in residues:
        idxs = members[key]
        heavy = sorted((i for i in idxs if mol.GetAtomWithIdx(i).GetAtomicNum() != 1),
                       key=lambda i: (_heavy_rank(mol.GetAtomWithIdx(i)), i))
        position = {i: n for n, i in enumerate(heavy)}
        hydrogens = sorted((i for i in idxs if mol.GetAtomWithIdx(i).GetAtomicNum() == 1),
                           key=lambda i: (position.get(parents.get(i), len(heavy)), i))
        order.extend(heavy)
        order.extend(hydrogens)
    if orphans:
        logger.warning(f"{len(orphans)} atom(s) without residue information kept at the end of the output")
    order.extend(orphans)
    return Chem.RenumberAtoms(mol, order)


def _free_name(name: str, used: set) -> Optional[str]:
    """First unused name with the same prefix and a higher last digit, else letters + number."""
    match = re.match(r"^(.*?)(\d)$", name)
    if match:
        prefix, last = match.group(1), int(match.group(2))
        for digit in range(last + 1, 10):
            if f"{prefix}{digit}" not in used:
                return f"{prefix}{digit}"
    letters = re.match(r"^[A-Za-z]*", name).group() or "X"
    for number in range(1, 1000):
        candidate = f"{letters}{number}"
        if len(candidate) > 4:
            break
        if candidate not in used:
            return candidate
    return None


def dedupe_atom_names(mol: Chem.Mol) -> List[Dict[str, Any]]:
    """Rename atoms whose name is already used in their residue; the first atom keeps the name.

    Returns one note per renamed atom: ``{"residue", "from", "to"}``.
    """
    keys, _parents = _residue_keys(mol)
    by_residue: Dict[ResidueKey, List[Chem.Atom]] = defaultdict(list)
    for atom in mol.GetAtoms():
        if keys[atom.GetIdx()] is not None and atom.GetPDBResidueInfo() is not None:
            by_residue[keys[atom.GetIdx()]].append(atom)

    notes: List[Dict[str, Any]] = []
    for key, atoms in by_residue.items():
        used = {a.GetPDBResidueInfo().GetName().strip() for a in atoms}
        seen: set = set()
        for atom in atoms:
            info = atom.GetPDBResidueInfo()
            name = info.GetName().strip()
            if name in seen:
                new = _free_name(name, used)
                if new is None:
                    logger.warning(f"No free atom name for duplicate {name} in residue {key}")
                    continue
                info.SetName(new)
                used.add(new)
                notes.append({"residue": f"{key[3]} {key[0]}{key[1]}{key[2]}".strip(), "from": name, "to": new})
                name = new
            seen.add(name)
    return notes


def _is_carbonyl_carbon(atom) -> bool:
    return atom.GetAtomicNum() == 6 and any(
        b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(atom).GetAtomicNum() == 8
        for b in atom.GetBonds()
    )


def number_amide_hydrogens(mol: Chem.Mol) -> int:
    """Number the two H of a side-chain amide NH2 1 and 2 (Asn ``HD21/HD22``, Gln ``HE21/HE22``).

    pypeptdb numbers two H on one heavy atom 2, 3, the CH2 convention. Every force field and wwPDB
    number an amide NH2 1, 2. Applies to an N with a Greek-letter name (not the backbone ``N``,
    not generic names such as ``N2``), exactly two H and a carbonyl-carbon neighbour; other NH2
    (neutral N-terminus, neutral Lys ``NZ``) keep their names. Returns the number of renamed H.
    """
    renamed = 0
    for atom in mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        if atom.GetAtomicNum() != 7 or info is None:
            continue
        match = _GREEK_NITROGEN.match(info.GetName().strip())
        hydrogens = [n for n in atom.GetNeighbors() if n.GetAtomicNum() == 1]
        if not match or len(hydrogens) != 2 or not any(_is_carbonyl_carbon(n) for n in atom.GetNeighbors()):
            continue
        hydrogens.sort(key=lambda h: (h.GetPDBResidueInfo().GetName().strip() if h.GetPDBResidueInfo() else "",
                                      h.GetIdx()))
        for number, h in enumerate(hydrogens, start=1):
            if h.GetPDBResidueInfo() is not None:
                h.GetPDBResidueInfo().SetName(f"H{match.group(1)}{match.group(2)}{number}")
                renamed += 1
    return renamed


def _pdb_atom_name(name: str, element: str) -> str:
    """Atom name in PDB columns 13-16: one-letter elements start in column 14 unless 4 characters long."""
    name = name.strip()
    if len(name) >= 4 or len(element) == 2:
        return f"{name:<4}"
    return f" {name:<3}"


def normalize_pdb_atom_names(mol: Chem.Mol) -> None:
    """Align every atom name on the PDB columns 13-16 (``" HA "``, ``" HB2"``, ``"HD21"``)."""
    for atom in mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        if info is not None:
            info.SetName(_pdb_atom_name(info.GetName(), atom.GetSymbol().upper()))


def finalize_output_mol(mol: Chem.Mol, *, no_hydrogens: bool) -> Chem.Mol:
    """Output layout for every 3D format: optional H removal, residue blocks, amide H, unique aligned names."""
    if no_hydrogens:
        logger.info("Removing hydrogens from the molecule")
        mol = Chem.RemoveHs(mol)
    mol = order_atoms_by_residue(mol)
    number_amide_hydrogens(mol)
    for note in dedupe_atom_names(mol):
        logger.info(f"Duplicate atom name {note['from']} in {note['residue']} renamed {note['to']}")
    normalize_pdb_atom_names(mol)
    return mol

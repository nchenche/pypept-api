import json
from typing import Any, Callable, Dict, List, Optional, Tuple
from io import StringIO

from pymongo.errors import PyMongoError

from pypeptdb.core.sequence import Sequence, correct_pdb_atoms
from pypeptdb.core.molecule import Molecule
from pypeptdb.core.converter import Converter
from pypeptdb.core.conformer import Conformer, ConformerConstants
from pypeptdb.core.conformer import SecStructPredictor

# RDKit modules
from rdkit import Chem
from rdkit.Chem import AllChem, MolToPDBBlock, rdDepictor, RWMol, rdAbbreviations
from rdkit.Chem.rdchem import Mol
from rdkit.Chem.Draw import rdMolDraw2D, MolsToGridImage
from rdkit.Geometry import Point3D

from app.services.utils import modify_svg
from app.services.structures import (
    CLASH_DISTANCE,
    clash_label,
    get_template_chains,
    resolve_slot_slice,
    extract_slot_backbones,
)
from app.lib.molecules import handle_protonation, protonate_romol_for_ph
from app.lib.conformer import (
    AtomMapping,
    ScaffoldMapping,
    assign_mapping_chains,
    build_slot_mapping,
    align_conformers_to_points,
    center_coord_maps,
    get_backbones,
    get_molecule,
    set_offset_backbones,
    embed_with_iterative_coordmap,
    preset_backbone_dihedrals,
    translate_fragments,
    iterative_embed,
    get_mappings,
)
from rdkit.Chem import rdDistGeom

from app.lib.embedding.bounds import (
    anchors_centroid_distance,
    bounds_digest,
    cis_peptide_bonds,
    preflight_conflicts,
    template_bounds,
)
from app.lib.embedding.failures import EmbedLog
from app.lib.embedding.options import ResolvedOptions, effective_timeout_s, resolve_options, to_dict
from app.lib.embedding.params import build_embed_params, resolve_force_trans_amides
from app.lib.embedding.rebuild_plan import ChainMapping, RebuildPlan, build_rebuild_plan
from app.lib.embedding.template_fit import template_fit, template_fit_log_entry
from app.lib.embedding.modes.local_rebuild import FragmentRebuildError, run_local_rebuild
from app.lib.embedding.template_model import extract_slot_residues
from app.lib.embedding.schedule import DebugSettings, fixed_seeds, legacy_seed
from app.lib.embedding.ss_quality import ss_quality
from app.lib.embedding.ss_segments import find_segments, make_mirror_fix, segment_bounds
from app.lib.embedding.validate import graph_stereo, stereo_mismatches
from app.services.embedding_options_service import local_rebuild_fallback_requested, template_job_mode

from pypeptdb.log import get_logger

logger = get_logger(__name__)


# ---------------------------------------------------------------------------
# Amino-acid sidechain abbreviation definitions for condensed depiction.
# Sorted longest-first so larger sidechains match before sub-patterns.
# Format per line: label  SMARTS  displayLabel  displayLabelW
# ---------------------------------------------------------------------------
_SIDECHAIN_ABBREV_TEXT = """
Trp	[*]Cc1c[nH]c2ccccc12	Trp	Trp
Tyr	[*]Cc1ccc(O)cc1	Tyr	Tyr
Phe	[*]Cc1ccccc1	Phe	Phe
His	[*]Cc1c[nH]cn1	His	His
Arg	[*]CCCNC(=N)N	Arg	Arg
Met	[*]CCSC	Met	Met
Gln	[*]CCC(=O)N	Gln	Gln
Glu	[*]CCC(=O)O	Glu	Glu
Lys	[*]CCCCN	Lys	Lys
Asn	[*]CC(=O)N	Asn	Asn
Asp	[*]CC(=O)O	Asp	Asp
Leu	[*]CC(C)C	Leu	Leu
Ile	[*]C(CC)C	Ile	Ile
Pro	[*]C1CCNC1	Pro	Pro
Thr	[*]C(O)C	Thr	Thr
Val	[*]C(C)C	Val	Val
Cys	[*]CS	Cys	Cys
Ser	[*]CO	Ser	Ser
"""

_SIDECHAIN_ABBREVS = rdAbbreviations.ParseAbbreviations(
    _SIDECHAIN_ABBREV_TEXT,
    removeExtraDummies=False,
    allowConnectionToDummies=False,
)


def condense_sidechains(romol: Mol, max_coverage: float = 0.4) -> Mol:
    """Collapse amino-acid sidechains into labelled superatoms.

    Each matched sidechain is replaced by a single carbon atom annotated
    with an ``atomNote`` property carrying the three-letter residue code.
    The peptide backbone (N-CA-C=O) remains fully drawn.

    Args:
        romol: RDKit molecule with 2-D coordinates already computed.
        max_coverage: Maximum fraction of molecule atoms an abbreviation
            may cover (default 0.4, passed to RDKit).

    Returns:
        A new ``Mol`` ready for SVG rendering with condensed labels.
    """
    condensed = rdAbbreviations.CondenseMolAbbreviations(
        romol, _SIDECHAIN_ABBREVS, maxCoverage=max_coverage,
    )

    # Collect labels deposited by CondenseMolAbbreviations on dummy atoms
    label_map: dict[int, str] = {}
    for atom in condensed.GetAtoms():
        if atom.HasProp("atomLabel"):
            label_map[atom.GetIdx()] = atom.GetProp("atomLabel")

    if not label_map:
        return condensed

    # Turn dummy atoms (atomicNum 0) into carbon so the drawer renders
    # a clean skeletal line instead of "*"
    rwmol = RWMol(condensed)
    for idx in label_map:
        atom = rwmol.GetAtomWithIdx(idx)
        atom.SetAtomicNum(6)
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(0)

    final_mol = rwmol.GetMol()

    # Recompute 2-D layout for the smaller graph
    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(final_mol, clearConfs=True)
    try:
        rdDepictor.NormalizeDepiction(final_mol)
    except Exception:
        pass

    # Attach labels *after* coord computation (which can clear props)
    for idx, label in label_map.items():
        final_mol.GetAtomWithIdx(idx).SetProp("atomNote", label)

    return final_mol


def _as_rgroup_labels(rgroup: Any) -> list[Any]:
    return list(rgroup) if isinstance(rgroup, (list, tuple)) else [rgroup]


def _single_or_list(labels: list[Any]) -> Any:
    return labels[0] if len(labels) == 1 else labels


def _clean_sdf_value(value: Any) -> str | None:
    if value is None:
        return None
    text = str(value).strip()
    if not text or text == "None":
        return None
    return text


def _sdf_list(value: Any) -> list[Any]:
    if isinstance(value, (list, tuple)):
        return list(value)
    if isinstance(value, str):
        return [item.strip() for item in value.split(",")]
    return []


def _attachment_leaving_groups(
    molecule: Molecule,
    attachment_idx: dict,
    residue_from_atom: dict,
) -> dict[tuple[int, str], str]:
    """Resolve final attachment atom/r-group pairs to leaving groups."""
    monomers = getattr(molecule, "monomers", []) or []
    monomers_by_residue = {
        monomer.get("res-idx"): monomer
        for monomer in monomers
        if isinstance(monomer, dict) and monomer.get("res-idx") is not None
    }

    resolved: dict[tuple[int, str], str] = {}
    for atom_idx, rgroup in attachment_idx.items():
        residue = residue_from_atom.get(atom_idx)
        monomer = monomers_by_residue.get(residue)
        if monomer is None and len(monomers_by_residue) == 1:
            monomer = next(iter(monomers_by_residue.values()))
        if monomer is None:
            continue

        rgroups = _sdf_list(monomer.get("m_Rgroups"))
        for label in _as_rgroup_labels(rgroup):
            try:
                slot = int(label)
            except (TypeError, ValueError):
                continue
            if slot < 0 or slot >= len(rgroups):
                continue
            leaving_group = _clean_sdf_value(rgroups[slot])
            if leaving_group is not None:
                resolved[(int(atom_idx), str(label))] = leaving_group.upper()

    return resolved


def _lookup_leaving_group(
    leaving_groups: dict[tuple[int, str], str] | None,
    atom_idx: int,
    rgroup_label: Any,
) -> str | None:
    if not leaving_groups:
        return None
    leaving_group = leaving_groups.get((atom_idx, str(rgroup_label)))
    if leaving_group is None:
        return None
    return leaving_group.strip().upper()


def _expose_attachment_hydrogens(
    mol: Mol,
    attachment_idx: dict,
    residue_from_atom: dict,
    leaving_groups: dict[tuple[int, str], str] | None = None,
) -> tuple[Mol, dict, dict]:
    """Make exactly the leaving-group H atoms visible for SVG rendering.

    When an attachment point sits on a hydrogen that is implicit (not drawn),
    this adds **only** as many visible nodes as there are R-group labels on
    that parent heavy atom – not all implicit H.

    **Carbon parents** are kept as the interactive target (the parent C
    itself stays in ``attachment_idx``):

    - *Terminal* carbons (degree 1, e.g. CH3): already visible via the
      drawer's ``explicitMethyl`` option — nothing to do.
    - *Non-terminal* carbons (degree ≥ 2, e.g. -CH2-): invisible skeletal
      vertices by default.  An explicit ``atomLabel`` (e.g. "CH2") is set
      so the carbon renders as visible text and can be highlighted.

    **Non-carbon heteroatoms** (S in H2S, N, O, ...): true ``H`` leaving
    groups are inserted as dummy atoms labelled ``"H"`` so RDKit's drawer
    renders each one as a distinct SVG node. ``OH`` leaving groups stay on
    the parent oxygen atom, which is labelled ``"OH"`` and remains the
    interactive attachment target.

    Only acts when the attachment heavy atom has implicit H; all other
    attachment entries are left untouched.
    """
    # Collect non-carbon parents that have implicit H together with their R-group labels.
    # Also collect non-terminal carbons that need an explicit label.
    parents_to_expose: list[tuple[int, list]] = []
    parent_labels_to_keep: dict[int, list] = {}
    heteroatom_labels_to_set: dict[int, str] = {}
    carbons_to_label: list[int] = []
    for atom_idx, rgroup in attachment_idx.items():
        atom = mol.GetAtomWithIdx(atom_idx)
        if atom.GetNumImplicitHs() == 0:
            continue
        if atom.GetAtomicNum() == 6:
            # Terminal carbons (degree 1, e.g. CH3) are already visible via
            # the drawer's explicitMethyl option → skip.
            # Non-terminal carbons (degree ≥ 2, e.g. -CH2-) are invisible
            # skeletal vertices → force an explicit label so the parent C
            # becomes visible and stays as the interactive attachment target.
            heavy_degree = sum(
                1 for nbr in atom.GetNeighbors() if nbr.GetAtomicNum() != 1
            )
            if heavy_degree >= 2:
                carbons_to_label.append(atom_idx)
            continue
        labels = _as_rgroup_labels(rgroup)
        labels_to_expose = []
        labels_to_keep = []
        for label in labels:
            leaving_group = _lookup_leaving_group(leaving_groups, atom_idx, label)
            if leaving_group == "OH":
                labels_to_keep.append(label)
                heteroatom_labels_to_set[atom_idx] = "OH"
            else:
                labels_to_expose.append(label)
        if labels_to_expose:
            parents_to_expose.append((atom_idx, labels_to_expose))
        if labels_to_keep:
            parent_labels_to_keep[atom_idx] = labels_to_keep

    if not parents_to_expose and not carbons_to_label and not heteroatom_labels_to_set:
        return mol, attachment_idx, residue_from_atom

    # Use RWMol to add exactly N dummy-"H" atoms per parent (N = len(labels))
    rwmol = RWMol(mol)
    new_attachment_idx = dict(attachment_idx)
    new_residue_map = dict(residue_from_atom)
    all_added_indices: list[int] = []
    _heteroatom_parents_to_label: list[tuple[int, str, int]] = []  # (idx, symbol, remaining_h)

    for parent_idx, rgroup_labels in parents_to_expose:
        n_to_add = len(rgroup_labels)
        parent_atom = rwmol.GetAtomWithIdx(parent_idx)
        n_implicit = parent_atom.GetNumImplicitHs()

        if n_implicit == 0:
            continue

        # Clamp: never add more nodes than available implicit H slots
        n_to_add = min(n_to_add, n_implicit)

        # Replace only true H leaving-group labels with dummy indices. Labels
        # for parent-level groups such as OH remain on the parent atom.
        kept_labels = parent_labels_to_keep.get(parent_idx, [])
        if kept_labels:
            new_attachment_idx[parent_idx] = _single_or_list(kept_labels)
        else:
            del new_attachment_idx[parent_idx]

        added_indices: list[int] = []
        for _ in range(n_to_add):
            # Dummy atom (atomicNum 0) – the drawer always renders these as
            # distinct nodes instead of folding them into the parent label.
            dummy = Chem.Atom(0)
            dummy.SetNoImplicit(True)
            dummy.SetNumExplicitHs(0)
            d_idx = rwmol.AddAtom(dummy)
            rwmol.AddBond(parent_idx, d_idx, Chem.BondType.SINGLE)
            added_indices.append(d_idx)

        all_added_indices.extend(added_indices)

        # Reduce the implicit-H count so the total valence stays correct
        n_remaining_implicit = n_implicit - n_to_add
        parent_atom.SetNoImplicit(True)
        parent_atom.SetNumExplicitHs(n_remaining_implicit)

        # Record this parent for explicit labeling after GetMol() to prevent
        # the drawer from folding remaining H into the parent's text label.
        _heteroatom_parents_to_label.append(
            (parent_idx, parent_atom.GetSymbol(), n_remaining_implicit)
        )

        # Assign R-group labels and residue names to the new nodes
        for i, d_idx in enumerate(added_indices):
            label = rgroup_labels[i] if i < len(rgroup_labels) else rgroup_labels[-1]
            new_attachment_idx[d_idx] = label
            if parent_idx in residue_from_atom:
                new_residue_map[d_idx] = residue_from_atom[parent_idx]

    # Build the final Mol without default sanitization (which would
    # recompute implicit H and undo our explicit-H adjustments).
    if all_added_indices:
        mol_h = Chem.Mol(rwmol)  # copy – no sanitization
        # Re-enforce NoImplicit on heteroatom parents so the drawer does not
        # fold any H back into the parent's text label.
        for p_idx, symbol, n_remaining_h in _heteroatom_parents_to_label:
            atom = mol_h.GetAtomWithIdx(p_idx)
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(n_remaining_h)
    else:
        mol_h = mol

    # Label dummy atoms as "H" for display
    for d_idx in all_added_indices:
        mol_h.GetAtomWithIdx(d_idx).SetProp("atomLabel", "H")

    for atom_idx, label in heteroatom_labels_to_set.items():
        mol_h.GetAtomWithIdx(atom_idx).SetProp("atomLabel", label)

    # Force non-terminal carbon parents to be visible by setting an explicit
    # label (e.g. "CH2", "CH", "C") so they are not hidden as skeletal vertices.
    for c_idx in carbons_to_label:
        c_atom = mol_h.GetAtomWithIdx(c_idx)
        n_h = c_atom.GetTotalNumHs()
        suffix = f"H{n_h}" if n_h > 1 else ("H" if n_h == 1 else "")
        c_atom.SetProp("atomLabel", f"C{suffix}")

    if not all_added_indices and not carbons_to_label and not heteroatom_labels_to_set:
        return mol, attachment_idx, residue_from_atom

    # Recompute 2D layout to position the new nodes
    try:
        rdDepictor.SetPreferCoordGen(True)
    except Exception:
        pass
    rdDepictor.Compute2DCoords(mol_h)
    try:
        rdDepictor.NormalizeDepiction(mol_h)
    except Exception:
        pass

    return mol_h, new_attachment_idx, new_residue_map


def _make_sequence(
    biln_sequence: str,
    *,
    db_name: str = "pepedit",
    owner_id: str | None = None,
):
    seq = Sequence(biln_sequence, db_name=db_name, owner_id=owner_id)
    return correct_pdb_atoms(seq, db_name=db_name, owner_id=owner_id)


def get_pdb_from_mol(mol: Mol):
    pdb_string, error = None, None
    try:
        pdb_string = MolToPDBBlock(mol)
    except Exception as e:
        error = e
        logger.error("Error in converting molecule to PDB string...")
        logger.error("Error description: {}".format(e))
    return pdb_string, error


def _to_biln(seq: str, *, db_name: str = "pepedit", owner_id: str | None = None) -> str:
    return Converter(helm=seq).get_biln()


def _to_helm(seq: str, *, db_name: str = "pepedit", owner_id: str | None = None) -> str:
    return Converter(biln=seq).get_helm()


def _to_smiles(seq: str, *, db_name: str = "pepedit", owner_id: str | None = None) -> str:
    romol = Molecule(_make_sequence(seq, db_name=db_name, owner_id=owner_id)).get_molecule(fmt="ROMol")
    return Chem.MolToSmiles(romol, canonical=True, isomericSmiles=True)


_CONVERTERS: Dict[str, Callable[..., str]] = {
    "biln": _to_biln,
    "helm": _to_helm,
    "smiles": _to_smiles,
}


def format_to(
    sequence: str,
    format_dest: str,
    *,
    db_name: str = "pepedit",
    owner_id: str | None = None,
) -> Tuple[Optional[str], Optional[str]]:
    """
    Convert sequences between HELM, BILN, and SMILES.

    Returns (result, error_message). `result` is None on failure.
    """
    if not sequence:
        return None, "Empty sequence provided."

    target = (format_dest or "").strip().lower()
    if target not in _CONVERTERS:
        return None, f"Unsupported target format '{format_dest}'."

    converter = _CONVERTERS[target]
    try:
        return converter(sequence, db_name=db_name, owner_id=owner_id), None
    except Exception as exc:
        logger.exception("Failed converting sequence to %s", target)
        return None, f"Conversion to {target} failed: {exc}"


# ---------------------------------------------------------------------------
# Open Babel export helper (pybel)
# ---------------------------------------------------------------------------
def _export_with_pybel(*, pdb_content: str | None, sdf_content: str) -> Tuple[str, str, str]:
    """
    Convert a structure string to Tripos MOL2 and PDBQT formats using Open Babel (pybel).

    Preference order:
    1) PDB input (best chance to preserve residue/chain information)
    2) SDF input (fallback; typically loses residue naming -> UNL)

    This is best-effort: if pybel is unavailable or conversion fails, empty
    strings are returned and a warning is logged.

    Args:
        pdb_content: PDB block string (optional). When present and parseable, it is
            used as the Open Babel input to preserve residue names.
        sdf_content: SDF/Molblock string (must contain 3D coordinates). Used as a
            fallback when PDB is missing or fails to parse.

    Returns:
        (mol2_tripos, pdbqt) – strings; empty on failure.
    """
    mol2_tripos = ""
    pdbqt = ""
    mmcif = ""

    try:
        from openbabel import pybel  # type: ignore
    except ImportError:
        logger.warning("pybel not available; MOL2_TRIPOS and PDBQT will be empty.")
        return mol2_tripos, pdbqt, mmcif

    ob_mol = None

    if pdb_content:
        try:
            ob_mol = pybel.readstring("pdb", pdb_content)
        except Exception as exc:
            logger.warning("Open Babel could not parse PDB input; falling back to SDF (%s)", exc)

    if ob_mol is None:
        try:
            ob_mol = pybel.readstring("sdf", sdf_content)
        except Exception as exc:
            logger.warning("Open Babel could not parse SDF input (%s)", exc)
            return mol2_tripos, pdbqt, mmcif

    try:
        # Generate MOL2 (Tripos SYBYL format)
        mol2_tripos = ob_mol.write("mol2")

        # Generate PDBQT for docking (AutoDock format)
        # Open Babel will assign Gasteiger charges automatically during write.
        pdbqt = ob_mol.write("pdbqt")

        # Generate mmCIF (macromolecular CIF)
        mmcif = ob_mol.write("mmcif")
    except Exception as exc:
        logger.warning("Open Babel export failed during write: %s", exc)

    return mol2_tripos, pdbqt, mmcif


def get_molecular_properties(mol: Mol) -> dict[str, Any]:
    """Export properties without RDKit trimming whitespace from string values."""
    props = mol.GetPropsAsDict()
    for name, value in props.items():
        if isinstance(value, str):
            props[name] = mol.GetProp(name)
    return props


def setup_molecular_properties(mol: Mol, biln: str) -> Mol:
    """
    Generate and set molecular properties for the given RDKit Mol object.

    Properties set:
    - BILN
    - HELM
    - SMILES
    - InChI
    - InChIKey
    - PDB
    - XYZ
    - SDF
    - SDF3D (MDL molblock with 3D coords)
    - MOL2_TRIPOS (Tripos MOL2 format via Open Babel, best-effort)
    - PDBQT (AutoDock PDBQT format via Open Babel, best-effort)
    - MMCIF (mmCIF format via Open Babel, best-effort)

    Args:
        mol (Mol): RDKit Mol object with 3D coordinates.
    Returns:
        Mol: RDKit Mol object with updated properties.
    """
    # mol.SetProp("BILN", biln)
    # mol.SetProp("HELM", format_to(sequence=biln, format_dest="helm")[0])
    # mol.SetProp("SMILES", Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True))
    # mol.SetProp("InChI", Chem.MolToInchi(mol))
    # mol.SetProp("InChIKey", Chem.InchiToInchiKey(mol.GetProp("InChI")))

    # Create a file-like buffer
    sio = StringIO()
    # Point the SDWriter to the buffer instead of a filename
    writer = Chem.SDWriter(sio)
    writer.write(mol)
    writer.close()
    sdf_content = sio.getvalue()

    mol.SetProp("PDB", Chem.MolToPDBBlock(mol))
    mol.SetProp("XYZ", Chem.MolToXYZBlock(mol))
    # mol.SetProp("SDF", sdf_content)
    mol.SetProp("SDF3D", Chem.MolToMolBlock(mol))

    # --- Open Babel exports (best-effort) ---
    mol2_tripos, pdbqt, mmcif = _export_with_pybel(pdb_content=mol.GetProp("PDB"), sdf_content=sdf_content)
    mol.SetProp("MOL2_TRIPOS", mol2_tripos)
    mol.SetProp("PDBQT", pdbqt)
    mol.SetProp("MMCIF", mmcif)

    return mol


def setup_molecular_properties_2d(
    mol: Mol,
    biln: str,
    *,
    db_name: str = "pepedit",
    owner_id: str | None = None,
) -> tuple[Mol, str]:
    """
    Set lightweight (non-3D) properties on `mol` and generate a 2D SDF payload.

    - Does NOT set PDB/XYZ (3D-related props).
    - Ensures 2D coordinates exist before writing SDF.

    Returns: (mol, sdf2_content)
    """
    mol.SetProp("BILN", biln)
    mol.SetProp("HELM", format_to(sequence=biln, format_dest="helm", db_name=db_name, owner_id=owner_id)[0] or "")
    mol.SetProp("SMILES", Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True))

    # InChI can fail depending on RDKit build/features; keep it best-effort.
    try:
        inchi = Chem.MolToInchi(mol)
        mol.SetProp("InChI", inchi)
        mol.SetProp("InChIKey", Chem.InchiToInchiKey(inchi))
    except Exception:
        pass

    # Ensure we have 2D coords for depiction/SDF2
    try:
        rdDepictor.SetPreferCoordGen(True)
    except Exception:
        pass
    try:
        rdDepictor.Compute2DCoords(mol, clearConfs=True)
        try:
            rdDepictor.NormalizeDepiction(mol)
        except Exception:
            pass
    except Exception:
        # If coords generation fails, we still write an SDF (may be less useful visually)
        pass

    sio = StringIO()
    writer = Chem.SDWriter(sio)
    writer.write(mol)
    writer.close()
    sdf2_content = sio.getvalue()

    mol.SetProp("SDF2", sdf2_content)

    return mol


def _sync_chiral_tags_from_reference(
    mol: Mol,
    reference_mol: Mol,
) -> None:
    """Copy per-atom chiral tags from a topology-matched reference molecule."""
    if mol.GetNumAtoms() != reference_mol.GetNumAtoms():
        return

    # mapping[i] = atom index in reference corresponding to mol atom i
    mapping = reference_mol.GetSubstructMatch(mol)
    if not mapping or len(mapping) != mol.GetNumAtoms():
        return

    for i, ref_i in enumerate(mapping):
        mol_atom = mol.GetAtomWithIdx(i)
        ref_atom = reference_mol.GetAtomWithIdx(ref_i)
        mol_atom.SetChiralTag(ref_atom.GetChiralTag())

    # Refresh stereochemistry annotations (e.g. CIP labels) after tag sync.
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)


def get_pdb(biln_sequence: str, *, db_name: str = "pepedit", owner_id: str | None = None):
    # Instantiate Sequence object and correct atom names
    seq = _make_sequence(biln_sequence, db_name=db_name, owner_id=owner_id)

    # Generate the RDKit object
    mol = Molecule(seq)
    romol = mol.get_molecule(fmt="ROMol")

    # get pdb string from rdkit.Chem Mol instance
    pdb_string, error = get_pdb_from_mol(romol)

    return pdb_string, error


def predict_secondary_structure(sequence: str, type: str = ""):
    # get sequence in fasta format (non-natural amino-acids are converted into Alanine)
    fasta = Conformer.get_peptide(sequence)

    # predict secondary structure
    secondary_structure, error = None, None
    try:
        secondary_structure = SecStructPredictor.predict_active_ss(fasta)
    except Exception as error:
        logger.error("Error in predicting the secondary structure...")
        logger.error("Error description: {}".format(error))

    return secondary_structure, error


def generate_secondary_structure(sequence, sec_struct: str):

    sequence = _make_sequence(sequence)

    # Generate the RDKit object
    molecule = Molecule(sequence)
    romol = molecule.get_molecule(fmt="ROMol")

    # Generate the conformer
    mol, error = None, None
    try:
        mol = Conformer.generate_conformer(
            romol, ss_value=sec_struct, generate_pdb=False
        )
    except Exception as error:
        logger.error("Error in predicting the secondary structure...")
        logger.error("Error description: {}".format(error))

    # get pdb string from rdkit.Chem Mol instance
    pdb_string, _ = get_pdb_from_mol(mol)

    return pdb_string, _


def generate_2d_depiction(
    sequence: str,
    mode: str = "local",
    width: int = 800,
    height: int = 800,
    svg_structure: str = "modified",
    is_atom_indices: bool = False,
    is_protonated: bool = False,
    ph_value: float = 7.4,
    db_name: str = "pepedit",
    owner_id: str | None = None,
    condensed: bool = False,
) -> Tuple[str, Molecule, str, str]:
    """
    Generate a 2D depiction of the molecule from the given sequence.

    Args:
        sequence (str): Peptide sequence in BILN format.
        mode (str, optional): Mode for computing 2D coordinates. Defaults to 'local'.
        width (int, optional): Width of the SVG image. Defaults to 800.
        height (int, optional): Height of the SVG image. Defaults to 800.
        svg_structure (str, optional): Type of SVG structure ('modified' or 'original'). Defaults to 'modified'.
        is_atom_indices (bool, optional): Whether to show atom indices. Defaults to False.
        is_protonated (bool, optional): Whether to protonate the molecule. Defaults to False.
        ph_value (float, optional): pH value for protonation. Defaults to 7.4.

    Returns:
        Tuple[str, Molecule, str, str]: SVG image string, Molecule object, SMILES string, HELM string.
    """
    logger.info("Generating 2D depiction for sequence")

    try:
        biln = sequence  # keep the original BILN string before we overwrite `sequence`

        # Generate HELM format
        helm = Converter(biln=sequence).get_helm()

        logger.info("pH value for protonation: {}".format(ph_value))

        # Generate the RDKit object
        sequence = _make_sequence(sequence, db_name=db_name, owner_id=owner_id)

        molecule = Molecule(sequence=sequence, depiction=mode)
        romol = molecule.get_molecule(fmt="ROMol")

        smiles = Chem.MolToSmiles(romol, canonical=True, isomericSmiles=True)

        # Mapping of atom indices to residue names
        residue_from_atom = {}
        for atom in romol.GetAtoms():
            idx = atom.GetIdx()
            if atom.HasProp("resname"):
                res = atom.GetProp("resname")
                residue_from_atom[idx] = res

        attachment_idx = molecule.attachment_idx
        attachment_leaving_groups = _attachment_leaving_groups(
            molecule,
            attachment_idx,
            residue_from_atom,
        )

        if is_protonated:
            protonated_smiles, protonated_romol, residue_from_atom, attachment_idx = (
                handle_protonation(
                    romol=romol,
                    smiles=smiles,
                    residue_from_atom=residue_from_atom,
                    molecule=molecule,
                    mode=mode,
                    ph_value=ph_value,
                )
            )
            smiles = protonated_smiles
            logger.info("Protonation step completed from generate_2d_depiction")
            logger.info(f"Protonated SMILES: {smiles}")
        # else:
        #     # Keep stereochemistry assignment consistent with protonated flow
        #     # before InChI generation (2D coords + chiral tags from structure).
        #     class FakeMolecule:
        #         mol = None

        #     fake_mol = FakeMolecule()
        #     fake_mol.mol = romol

        #     if mode == "rdkit":
        #         rdDepictor.SetPreferCoordGen(True)
        #         rdDepictor.Compute2DCoords(romol, clearConfs=True)
        #     elif mode == "local":
        #         AllChem.Compute2DCoords(romol, clearConfs=True)
        #         Chem.AssignAtomChiralTagsFromStructure(romol)
        #         Molecule._Molecule__fixDihedrals(fake_mol)

        #     # pypeptdb-generated non-protonated ROMols can carry opposite
        #     # chiral tags for some residues (e.g. Abu) compared to the
        #     # protonation round-trip path. Reuse the latter as a reference
        #     # for chirality tags without changing protonation state.
        #     try:
        #         reference_mol, _ = protonate_romol_for_ph(
        #             romol,
        #             ph_value=ph_value,
        #             add_explicit_h=False,
        #         )
        #         _sync_chiral_tags_from_reference(romol, reference_mol)
        #     except Exception:
        #         # Best-effort only: keep current tags if reference build fails.
        #         pass

        # Generate a 2D SDF payload (stored on the RDKit mol as "SDF2")
        mol_with_props = protonated_romol if is_protonated else romol
        mol_with_props = setup_molecular_properties_2d(
            mol_with_props,
            biln=biln,
            db_name=db_name,
            owner_id=owner_id,
        )

        # Optionally condense amino-acid sidechains into labelled superatoms
        _draw_mol = protonated_romol if is_protonated else romol

        # Expose implicit H that are attachment points so they render in SVG
        _draw_mol, attachment_idx, residue_from_atom = _expose_attachment_hydrogens(
            _draw_mol,
            attachment_idx,
            residue_from_atom,
            leaving_groups=attachment_leaving_groups,
        )

        if condensed:
            _draw_mol = condense_sidechains(_draw_mol)

        # Draw molecule in svg format using rdkit.rdMolDraw2D
        drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
        drawer_options = drawer.drawOptions()
        drawer_options.addAtomIndices = is_atom_indices
        drawer_options.addBondIndices = False
        drawer_options.comicMode = False
        drawer_options.explicitMethyl = True
        drawer_options.scaleBondWidth = True
        # drawer_options.useMolBlockWedging = True
        drawer_options.bondLineWidth = 3.0

        # Generate the SVG image
        svg = MolsToGridImage(
            [_draw_mol],
            useSVG=True,
            molsPerRow=1,
            subImgSize=(width, height),
            drawOptions=drawer_options,
        )

        if svg_structure == "modified":
            # Reclassify bonds that pypeptdb labelled as "peptide" but that
            # are not true amide (N–C=O) peptide bonds.  This happens for
            # non-standard monomers (e.g. H2S bridged via S–S) where the
            # library defaults to "peptide" for the first inter-residue bond.
            for bond in molecule.bonds:
                if bond["bound_type"] != "peptide":
                    continue
                atom_indices = bond.get("atoms", [])
                if len(atom_indices) != 2:
                    continue
                a1 = romol.GetAtomWithIdx(atom_indices[0])
                a2 = romol.GetAtomWithIdx(atom_indices[1])
                atomic_nums = {a1.GetAtomicNum(), a2.GetAtomicNum()}
                # A real peptide bond is N(7)–C(6); anything else is "other".
                if atomic_nums != {6, 7}:
                    bond["bound_type"] = "other"

            svg = modify_svg(
                svg_content=svg,
                residue_from_atom=residue_from_atom,
                all_attachment_atom_indices=attachment_idx,
                bounds_data=molecule.bonds,
            )

        # Get non-peptide bond list ; list of lists
        # Each sublist contains the indices of the two residues that are connected by a non-peptide bond
        non_peptide_bondlist = []
        for bond in molecule.bonds:
            if bond["bound_type"] != "peptide":
                non_peptide_bondlist.append(bond["residues"])

        # Remove unwanted keys from monomers and initialize bond_idx
        keys_to_remove = [
            "m_romol",
            "m_Rgroups",
            "m_attachmentPointIdx",
            "combine_offset",
            "offset",
        ]
        for monomer in molecule.monomers:
            monomer["bond_idx"] = []  # Initialize bond_idx as an empty list
            _ = [
                monomer.pop(key, None) for key in keys_to_remove
            ]  # Remove unwanted keys

            for idx, bond in enumerate(non_peptide_bondlist):
                if monomer["res-idx"] not in bond:
                    continue
                monomer["bond_idx"].append(idx)

        # return svg, molecule, smiles, helm, _sdf2, mol_with_props
        return svg, molecule, mol_with_props

    except PyMongoError as ce:
        logger.error(f"ConnectionError: {ce}")
        raise ce
    except ValueError as ve:
        logger.error(f"ValueError: {ve}")
        raise ve
    except Exception as e:
        logger.error(f"Unexpected error: {e}")
        raise e


def generate_pdb(
    biln_sequence: str,
    without_ss: bool = True,
    secstruct: str = None,
    outname: str = None,
    no_hydrogens: bool = False,
    is_protonated: bool = False,
    ph_value: float = 7.4,
    db_name: str = "pepedit",
    owner_id: str | None = None,
):
    """
    Generates a 3D structure for the given sequence and optionally saves it to a PDB file.

    :param biln_sequence: Peptide sequence in BILN format
    :param without_ss: If True, skips secondary structure prediction
    :param secstruct: Optional user-provided secondary structure
    :param outname: Base path (without extension) for output PDB file
    :return: RDKit ROMol object
    """
    if not biln_sequence:
        raise ValueError("Empty BILN sequence received")

    logger.info("Initializing sequence object and correcting atom names")
    seq = _make_sequence(biln_sequence, db_name=db_name, owner_id=owner_id)

    logger.info("Generating RDKit ROMol")
    molecule = Molecule(seq, depiction="local")
    romol = molecule.get_molecule(fmt="ROMol")

    # Get the SMILES string from the RDKit ROMol object
    smiles = Chem.MolToSmiles(romol, canonical=True, isomericSmiles=True)

    if is_protonated:
        # --- Protonate before conformer generation ---
        logger.info("Protonating ROMol according to pH before conformer generation")
        try:
            romol_protonated, protonated_smiles = protonate_romol_for_ph(
                romol, ph_value=ph_value
            )
            romol = romol_protonated
            smiles = protonated_smiles
        except Exception as e:
            logger.warning(
                f"Protonation before conformer generation failed ({e}); "
                "falling back to non-protonated ROMol."
            )
        logger.info("Protonation step completed from generate_pdb")
        logger.info(f"Protonated SMILES: {smiles}")

    ss_input = None
    if not without_ss:
        logger.info("Secondary structure prediction enabled")
        try:
            fasta = Conformer.get_peptide(biln_sequence)
        except Exception as e:
            raise ValueError(f"Error in extracting peptide sequence: {e}")
        sequence_length = seq.length()

        if secstruct:
            logger.info("Validating user-provided secondary structure")
            invalid = [
                v for v in secstruct if v not in ConformerConstants.expected_ss_symbols
            ]
            if invalid:
                raise ValueError(
                    f"Invalid secondary structure symbols: {', '.join(invalid)}. "
                    f"Expected: {', '.join(ConformerConstants.expected_ss_symbols)}"
                )
            if len(secstruct) != sequence_length:
                raise ValueError(
                    f"Secondary structure length ({len(secstruct)}) does not match peptide length ({sequence_length})."
                )
            ss_input = secstruct
        else:
            logger.info("Predicting secondary structure from sequence")
            ss_input = SecStructPredictor.predict_active_ss(fasta)
    else:
        logger.info("Skipping secondary structure prediction")

    logger.info(f"** SS input for conformer generation: {ss_input}")

    # Generate the conformer; this will also generate a PDB file named with `output_name`
    romol = Conformer.generate_conformer(
        romol,
        ss_value=ss_input,
        output_name=outname,
        isRandomCoordsWithSS=True,
        generate_pdb=True,
    )

    if no_hydrogens:
        logger.info("Removing hydrogens from the molecule")
        romol = Chem.RemoveHs(romol)
    pdb_string = MolToPDBBlock(romol)  # romol

    # smiles = Chem.MolToSmiles(romol_no_hydrogens, canonical=True, isomericSmiles=True)
    sdf_string = Chem.MolToMolBlock(romol, includeStereo=True)

    # Write SMILES string
    # with open(f"{outname}.smi", "w") as smi_out:
    #     smi_out.write(smiles.strip() + "\n")

    # # Write SDF string
    # with open(f"{outname}.sdf", "w") as sdf_out:
    #     sdf_out.write(sdf_string.strip() + "\n")
    return pdb_string, smiles, sdf_string


def _start_embed_log(embed_log: EmbedLog | None, resolved: ResolvedOptions) -> None:
    if embed_log is not None:
        embed_log.start(
            mode=resolved.mode,
            options=to_dict(resolved.options),
            fingerprint=resolved.fingerprint,
            sources=resolved.sources,
            notices=list(resolved.notices),
        )


def _embedding_runtime(
    resolved: ResolvedOptions,
    embed_log: EmbedLog | None,
    *,
    timeout_s: float,
    force_trans_amides: bool | None = None,
    bounds_mat=None,
) -> Dict[str, Any]:
    """Keyword arguments for the attempt loops: a fresh parameter object per call, seeds,
    time budget, optional per-attempt debug mode and the log."""
    emb = resolved.options.embedding
    logging_opts = resolved.options.logging

    def make_params(seed: int, coord_map, separately: bool):
        return build_embed_params(
            emb,
            seed=seed,
            coord_map=coord_map,
            bounds_mat=bounds_mat,
            force_trans_amides=force_trans_amides,
            embed_fragments_separately=separately,
            timeout_s=timeout_s,
            track_failures=logging_opts.track_failures,
        )

    return {
        "params_factory": make_params,
        "embed_log": embed_log,
        "pipeline_mode": resolved.mode,
        "seed_source": legacy_seed if emb.random_seed < 0 else fixed_seeds(emb.random_seed),
        "time_budget_s": emb.time_budget_s,
        "debug": DebugSettings(max_calls=logging_opts.debug_max_calls) if logging_opts.debug_per_attempt else None,
        "bounds_hash": bounds_digest(bounds_mat),
    }


def _resolve_timeout(resolved: ResolvedOptions, rd_mol: Mol, embed_log: EmbedLog | None) -> float:
    emb = resolved.options.embedding
    timeout_s = effective_timeout_s(emb, rd_mol.GetNumAtoms())
    if embed_log is not None:
        embed_log.notice(
            "timeout_resolved", timeout_s=timeout_s, n_atoms=rd_mol.GetNumAtoms(),
            automatic=emb.timeout_s is None, scale=emb.timeout_scale,
        )
    return timeout_s


MAX_REPORTED_CONFLICTS = 50


def template_preflight(
    rd_mol_h: Mol,
    pp_mol: Molecule,
    anchors: Dict[int, Point3D],
    resolved: ResolvedOptions,
) -> Dict[str, Any]:
    """Checks run before a template embedding (plan §5), shared with the mapping dry run.

    - anchor pairs whose template distance violates RDKit's default bounds;
    - cis peptide bonds of the template and the resolved ``forceTransAmides``;
    - distance of the template from the origin (the coordMap is re-centred before embedding).
    """
    emb = resolved.options.embedding
    use_macrocycle_14config = bool(getattr(rdDistGeom, emb.method)().useMacrocycle14config)
    conflicts = preflight_conflicts(rd_mol_h, anchors, use_macrocycle_14config=use_macrocycle_14config)
    cis = [
        bond
        for bb_chain in get_backbones(molecule=pp_mol).values()
        for bond in cis_peptide_bonds(rd_mol_h, bb_chain, anchors)
    ]
    if emb.force_trans_amides == "auto":
        force_trans = not cis
    else:
        force_trans = resolve_force_trans_amides(emb.force_trans_amides)
    by_kind = {kind: [c for c in conflicts if c.kind == kind] for kind in ("geometry", "hbond", "bond_length")}
    return {
        "anchors": len(anchors),
        "n_conflicts": len(conflicts),
        # bond_length (force-field vs experimental bond lengths) and hbond (helix/sheet H-bonds) are
        # expected with experimental templates and handled by the template-consistent bounds;
        # only "geometry" conflicts point at a real problem (mapping, chirality, cis/trans, clash).
        "n_geometry_conflicts": len(by_kind["geometry"]),
        "n_hbond_conflicts": len(by_kind["hbond"]),
        "n_bond_length_conflicts": len(by_kind["bond_length"]),
        "max_geometry_violation": round(max((c.violation for c in by_kind["geometry"]), default=0.0), 3),
        "conflicts": [c.to_dict() for c in conflicts[:MAX_REPORTED_CONFLICTS]],
        "cis_bonds": cis,
        "force_trans_amides": force_trans,
        "cis_template_vs_forced_trans": bool(cis) and force_trans,
        "template_distance_from_origin": round(anchors_centroid_distance(anchors), 1),
        "use_macrocycle_14config": use_macrocycle_14config,
    }


def _ideal_ss_setup(
    rd_mol: Mol,
    pp_mol: Molecule,
    constraints: List[str],
    resolved: ResolvedOptions,
    embed_log: EmbedLog | None,
) -> Tuple[Dict[int, Point3D] | None, Any, Any, List[Any], List[Any]]:
    """SS constraints as ideal-geometry segments (``embedding.ss_method = "ideal_segments"``).

    No pregeneration: the largest feasible segment is held by coordMap at its ideal coordinates,
    the other kept segments by the bounds matrix; coil residues are free. Segments that cannot be
    held (too short, or incompatible with the topology, e.g. inside a short disulfide loop) are
    dropped with an ``ss_segment_dropped`` notice. Returns ``(coord_map, bounds_mat, accept, kept,
    dropped)``; the first three are ``None`` when no segment is kept (plain embedding).
    """
    emb = resolved.options.embedding
    backbone_by_chain = get_backbones(molecule=pp_mol, add_chirality=True)
    segments, dropped = find_segments(rd_mol, backbone_by_chain, constraints)
    use_macrocycle_14config = bool(getattr(rdDistGeom, emb.method)().useMacrocycle14config)
    bounds_mat, kept, conflicts = segment_bounds(
        rd_mol, segments, tolerance=emb.ss_bounds_tolerance, use_macrocycle_14config=use_macrocycle_14config,
    )
    dropped = sorted(dropped + conflicts, key=lambda d: (d.chain, d.start))
    for seg in dropped:
        logger.info(f"SS segment {seg.label} (chain {seg.chain}) dropped: {seg.reason}")
        if embed_log is not None:
            embed_log.notice("ss_segment_dropped", chain=seg.chain, ss=seg.code, residues=seg.label,
                             reason=seg.reason)
    if embed_log is not None:
        embed_log.notice(
            "ss_segments", method="ideal_segments", tolerance=emb.ss_bounds_tolerance,
            kept=[{"chain": s.chain, "residues": s.label} for s in kept], dropped=len(dropped),
            coord_map=({"chain": kept[0].chain, "residues": kept[0].label, "anchors": len(kept[0].anchors)}
                       if kept else None),
        )
    if not kept:
        logger.info("No SS segment can be held; embedding without SS constraints.")
        if embed_log is not None:
            embed_log.notice("ss_no_segment_kept", dropped=len(dropped))
        return None, None, None, kept, dropped
    accept = make_mirror_fix(graph_stereo(rd_mol), embed_log=embed_log)
    return dict(kept[0].anchors), bounds_mat, accept, kept, dropped


def _log_ss_quality(
    rd_mol: Mol,
    pp_mol: Molecule,
    constraints: List[str],
    method: str,
    ss_segments: Tuple[List[Any], List[Any]] | None,
    embed_log: EmbedLog | None,
    report: Dict[str, Any] | None,
) -> None:
    """``ss_quality`` of the first conformer, in the job log and ``report`` (never raises).

    ``ideal_segments`` is measured on its kept segments; ``legacy`` on every H/E run (≥ 2 residues).
    """
    try:
        backbone_by_chain = get_backbones(molecule=pp_mol, add_chirality=True)
        if ss_segments is None:
            segments, dropped = find_segments(rd_mol, backbone_by_chain, constraints)[0], []
        else:
            segments, dropped = ss_segments
        quality = ss_quality(rd_mol, backbone_by_chain, segments, method=method, dropped=dropped)
    except Exception:  # noqa: BLE001 - a report must never fail the job
        logger.warning("SS quality report failed", exc_info=True)
        return
    logger.info(f"SS quality: {quality}")
    if embed_log is not None:
        embed_log.add({"type": "ss_quality", **quality})
    if report is not None:
        report["ss_quality"] = quality


def generate_conformer(
    biln: str,
    constraints: List[str] = [],
    no_hydrogens: bool = True,
    is_protonated: bool = True,
    ph_value: float = 7.4,
    db_name: str = "pepedit",
    owner_id: str | None = None,
    embed_params: dict | None = None,
    num_confs: int | None = None,
    progress_callback=None,
    mapping_ratios: List[Tuple[float, int]] | None = None,
    embedding_options: dict | None = None,
    embed_log: EmbedLog | None = None,
    report: Dict[str, Any] | None = None,
):
    """Embed ``biln`` without template (iterative ETKDG, optional SS constraints).

    Options are resolved by :func:`app.lib.embedding.options.resolve_options` (mode
    ``no_template``): the defaults reproduce the former behaviour. ``embed_params``,
    ``num_confs`` and ``mapping_ratios`` are legacy inputs mapped onto those options.
    Every embedding call is recorded in ``embed_log`` when given. With SS constraints, an
    ``ss_quality`` entry is logged and stored in ``report["ss_quality"]`` when ``report`` is given.
    """
    resolved = resolve_options(
        embedding_options,
        mode="no_template",
        embed_params=embed_params,
        mapping_ratios=mapping_ratios,
        num_confs=num_confs,
    )
    emb = resolved.options.embedding
    logger.info(f"Embedding options ({resolved.fingerprint}): {to_dict(resolved.options)['embedding']}")
    _start_embed_log(embed_log, resolved)

    if progress_callback is not None:
        progress_callback({"stage": "setup", "message": "Setting up BILN molecule"})

    ####### SETTING UP BILN MOLECULE ########
    logger.info("Setting up BILN molecule from sequence")
    rd_mol, pp_mol, pp_seq = get_molecule(biln, db_name=db_name, owner_id=owner_id)
    n_chains = pp_seq.s_chains["s_nChains"]

    if is_protonated:
        # --- Protonate before conformer generation ---
        logger.info("Protonating ROMol according to pH before conformer generation")
        if progress_callback is not None:
            progress_callback({"stage": "protonation", "message": f"Protonating molecule at pH {ph_value}"})
        try:
            romol_protonated, protonated_smiles = protonate_romol_for_ph(
                rd_mol, ph_value=ph_value
            )
            rd_mol = romol_protonated
        except Exception as e:
            logger.warning(
                f"Protonation before conformer generation failed ({e}); "
                "falling back to non-protonated ROMol."
            )
        logger.info("Protonation step completed from generate_pdb")

    rd_mol = Chem.AddHs(rd_mol)
    Conformer.fix_hydrogen_atom_names(rd_mol)
    coord_maps = None
    ss_bounds_mat = None
    ss_accept = None
    ss_segments = None

    if constraints and emb.ss_method == "ideal_segments":
        logger.info("Setting up secondary structure constraints (ideal segments)")
        if progress_callback is not None:
            progress_callback({"stage": "constraints", "message": "Building ideal secondary-structure segments"})
        coord_maps, ss_bounds_mat, ss_accept, kept, dropped = _ideal_ss_setup(
            rd_mol, pp_mol, constraints, resolved, embed_log
        )
        ss_segments = (kept, dropped)
    elif constraints:
        ####### SETTING UP SECONDARY STRUCTURE CONSTRAINTS ########
        logger.info("Setting up secondary structure constraints for embedding")
        if progress_callback is not None:
            progress_callback(
                {
                    "stage": "constraints",
                    "message": "Applying secondary structure constraints",
                }
            )
        # 1. Get backbones per chain
        backbone_by_chain = get_backbones(molecule=pp_mol, add_chirality=True)

        # 2. Preset backbone dihedrals based on constraints
        for chain_idx, bb_chain in backbone_by_chain.items():
            logger.info(
                f"Processing chain {chain_idx} for SS constraints {constraints[chain_idx]}"
            )
            preset_backbone_dihedrals(
                mol=rd_mol, backbone=bb_chain, dssp=constraints[chain_idx], embed_log=embed_log
            )

        # 3. Get 3D positions mapping of backbone atoms from current conformer
        coord_maps = {}
        preset_conformer = rd_mol.GetConformer()
        for chain_idx, bb_chain in backbone_by_chain.items():
            if not bb_chain:
                continue
            for bb_atoms in bb_chain:
                for atom_idx in bb_atoms.values():
                    if not isinstance(atom_idx, int):
                        continue
                    pos = preset_conformer.GetAtomPosition(int(atom_idx))
                    coord_maps[atom_idx] = Point3D(pos.x, pos.y, pos.z)

    ####### EMBEDDING ########
    logger.info("Starting embedding process")
    if progress_callback is not None:
        progress_callback({"stage": "embedding", "message": "Starting iterative embedding"})

    runtime = _embedding_runtime(
        resolved, embed_log, timeout_s=_resolve_timeout(resolved, rd_mol, embed_log), bounds_mat=ss_bounds_mat,
    )
    if ss_accept is not None:
        runtime["accept"] = ss_accept
    result = iterative_embed(
        rd_mol,
        coord_maps,
        mapping_ratios=[tuple(pair) for pair in emb.attempt_schedule],
        numConfs=emb.num_conformers,
        progress_callback=progress_callback,
        **runtime,
    )

    if not result:
        logger.error("Embedding failed for all conformers.")
        if progress_callback is not None:
            progress_callback({"stage": "failed", "message": "Embedding failed"})
        return result, None

    if constraints:
        _log_ss_quality(rd_mol, pp_mol, constraints, emb.ss_method, ss_segments, embed_log, report)

    # Post-processing: translate fragments if multiple disconnected parts
    fragments = Chem.GetMolFrags(rd_mol, asMols=False, sanitizeFrags=False)
    if len(fragments) > 1:
        translate_fragments(rd_mol, padding=5)

    # Remove hydrogens if specified
    if no_hydrogens:
        logger.info("Removing hydrogens from the molecule")
        if progress_callback is not None:
            progress_callback({"stage": "post", "message": "Removing hydrogens"})
        rd_mol = Chem.RemoveHs(rd_mol)

    # Generate and set molecular properties
    if progress_callback is not None:
        progress_callback({"stage": "finalize", "message": "Generating outputs"})
    rd_mol = setup_molecular_properties(mol=rd_mol, biln=biln)

    if progress_callback is not None:
        progress_callback({"stage": "success", "message": "Done"})

    return result, rd_mol


def build_template_mapping(
    *,
    pp_mol: Molecule,
    n_chains: int,
    template_id: str,
    scaffold_mappings: list | None,
    context: Dict[str, Any] | None = None,
) -> Tuple[Dict[int, AtomMapping], Dict[str, Any]]:
    """Build template coordinate constraints and a per-position report.

    Shared by conformer generation and the mapping dry-run endpoint so that the
    editor shows exactly what the job will apply. Raises ValueError for invalid
    mappings (unknown chain, empty selection, chain pairing errors).

    ``context`` (optional) receives the template data the rebuild plan needs:
    ``{"pdb_text", "chains": {chain_idx: {"chain_id", "offset", "slots", "slot_backbones",
    "positions"}}}``.

    Report shape::

        {"chains": [{"seq_idx", "chain_id", "start", "end", "start_icode", "end_icode",
                     "positions": [...], "summary": {...}}],
         "issues": [{"seq_idx", "index", "code", "severity", "message"}],
         "warnings": [str], "blocking": bool, "anchors_total": int,
         "clashes": [...]}   # template atom clashes among the mapped residues (stored at upload)
    """
    pdb_text, template_chains, template_doc = get_template_chains(template_id)
    chains_by_id = {str(c.get("id")): c for c in template_chains or []}
    if context is not None:
        context.update({"pdb_text": pdb_text, "chains": {}})

    mapping_objs = get_mappings(scaffold_mappings or [])
    enabled = [sm for sm in mapping_objs if sm.enabled]
    if len(enabled) > n_chains:
        raise ValueError("More enabled scaffold mappings than BILN chains.")
    chain_indices = assign_mapping_chains(enabled, n_chains)

    backbone_by_chain = get_backbones(molecule=pp_mol, add_chirality=True)
    offsets: List[int] = [0] * n_chains
    for chain_idx, sm in zip(chain_indices, enabled):
        offsets[chain_idx] = sm.offset
    backbone_by_chain = set_offset_backbones(bb_by_chain=backbone_by_chain, offsets=offsets)

    atom_mappings_by_chain: Dict[int, AtomMapping] = {}
    report_chains: List[Dict[str, Any]] = []
    flat_issues: List[Dict[str, Any]] = []
    mapped_keys: set = set()

    for chain_idx, sm in zip(chain_indices, enabled):
        chain = chains_by_id.get(str(sm.chain_id))
        if chain is None:
            raise ValueError(f"Template chain '{sm.chain_id}' not found in template {template_id}.")
        slots = resolve_slot_slice(
            chain.get("residues") or [],
            sm.start,
            sm.end,
            start_icode=sm.start_icode,
            end_icode=sm.end_icode,
        )
        if not slots:
            raise ValueError(
                f"No template residues selected for chain '{sm.chain_id}' ({sm.start}-{sm.end})."
            )
        slot_backbones, _slot_warnings = extract_slot_backbones(pdb_text, str(sm.chain_id), slots)
        atom_mapping, positions = build_slot_mapping(
            backbone_chain=backbone_by_chain.get(chain_idx, []),
            slot_backbones=slot_backbones,
            manual_masks=sm.manual_masks or [],
        )
        atom_mappings_by_chain[chain_idx] = atom_mapping
        if context is not None:
            context["chains"][chain_idx] = {
                "chain_id": str(sm.chain_id), "offset": int(sm.offset or 0), "slots": slots,
                "slot_backbones": slot_backbones, "positions": positions,
            }

        mapped_keys.update(
            (str(sm.chain_id), int(pos["resid"]), str(pos.get("icode") or ""))
            for pos in positions
            if pos.get("resid") is not None and pos.get("status") not in _UNMAPPED_POSITION_STATUSES
        )
        summary: Dict[str, int] = {}
        for pos in positions:
            summary[pos["status"]] = summary.get(pos["status"], 0) + 1
            for issue in pos["issues"]:
                summary[issue["severity"]] = summary.get(issue["severity"], 0) + 1
                flat_issues.append({"seq_idx": chain_idx, "index": pos["index"], **issue})
        report_chains.append({
            "seq_idx": chain_idx,
            "chain_id": str(sm.chain_id),
            "start": sm.start,
            "end": sm.end,
            "start_icode": sm.start_icode,
            "end_icode": sm.end_icode,
            "anchors": len(atom_mapping.position_map),
            "positions": positions,
            "summary": summary,
        })

    clashes = mapped_template_clashes((template_doc or {}).get("clashes"), mapped_keys)
    warnings = [i["message"] for i in flat_issues if i["severity"] in ("warning", "error")]
    if clashes:
        warnings.append(
            f"Template atom clashes among the mapped residues: {len(clashes)} pair(s) of non-bonded heavy "
            f"atoms closer than {CLASH_DISTANCE} Å (worst: "
            + "; ".join(clash_label(c) for c in clashes[:3])
            + "). Unchanged residues keep these coordinates: the minimisation pushes them apart, or the job "
            "fails its clash check. Ignore a pair that is a covalent link of your design (missing LINK/CONECT)."
        )
    report = {
        "chains": report_chains,
        "issues": flat_issues,
        "warnings": warnings,
        "blocking": any(i["severity"] == "error" for i in flat_issues),
        "anchors_total": sum(len(m.position_map) for m in atom_mappings_by_chain.values()),
        "clashes": clashes,
    }
    return atom_mappings_by_chain, report


_UNMAPPED_POSITION_STATUSES = ("masked", "unresolved", "beyond_design")


def mapped_template_clashes(clashes: Any, mapped_keys: set) -> List[Dict[str, Any]]:
    """Template clashes (``find_atom_clashes`` records) whose two atoms are in mapped residues
    (``(chain id, resid, icode)`` keys); those coordinates can reach the conformer."""
    out = []
    for c in clashes or []:
        atoms = c.get("atoms") or []
        keys = [(str(a.get("chain")), int(a.get("resid")), str(a.get("icode") or "")) for a in atoms]
        if len(keys) == 2 and all(k in mapped_keys for k in keys):
            out.append(c)
    return out


def template_rebuild_plan(
    rd_mol: Mol,
    pp_mol: Molecule,
    mapping_context: Dict[str, Any],
    resolved: ResolvedOptions,
) -> RebuildPlan:
    """Local rebuild plan (plan §4.2–§4.5) for a mapping built with ``build_template_mapping(context=...)``."""
    pdb_text = mapping_context["pdb_text"]
    chain_maps = {
        int(chain_idx): ChainMapping(
            chain=int(chain_idx),
            template_chain_id=c["chain_id"],
            offset=c["offset"],
            positions=c["positions"],
            slot_backbones=c["slot_backbones"],
            residues=extract_slot_residues(pdb_text, c["chain_id"], c["slots"]),
        )
        for chain_idx, c in mapping_context["chains"].items()
    }
    return build_rebuild_plan(
        Chem.RemoveHs(rd_mol),
        pp_mol,
        chain_maps,
        resolved.options.template,
        backbone_by_chain=get_backbones(molecule=pp_mol, add_chirality=True),
    )


def template_mapping_report(
    biln: str,
    template_id: str,
    scaffold_mappings: list | None,
    *,
    db_name: str = "pepedit",
    owner_id: str | None = None,
    embedding_options: dict | None = None,
    include_preflight: bool = True,
) -> Dict[str, Any]:
    """Dry run of the template mapping (no embedding) for the editor pre-flight check.

    With ``include_preflight`` the report also carries ``preflight`` (bounds conflicts, cis
    peptide bonds, resolved ``force_trans_amides``), computed as the job will (plan §5).

    ``rebuild_plan`` describes what the local rebuild mode does with this mapping: the action
    per residue, the fragments with their boundary atoms, anchors, caps and crosslinks, and the
    mode it routes to (plan §4). Template jobs follow it by default (decision Q26).
    """
    rd_mol, pp_mol, pp_seq = get_molecule(biln, db_name=db_name, owner_id=owner_id)
    n_chains = pp_seq.s_chains["s_nChains"]
    context: Dict[str, Any] = {}
    mappings, report = build_template_mapping(
        pp_mol=pp_mol,
        n_chains=n_chains,
        template_id=template_id,
        scaffold_mappings=scaffold_mappings,
        context=context,
    )
    plan_options = resolve_options(embedding_options, mode="local_rebuild")
    try:
        report["rebuild_plan"] = template_rebuild_plan(rd_mol, pp_mol, context, plan_options).to_dict()
    except Exception as exc:  # noqa: BLE001 - the plan is additive; keep the mapping report usable
        logger.exception("Rebuild plan failed")
        report["rebuild_plan"] = None
        report["rebuild_plan_error"] = str(exc)
    if include_preflight:
        resolved = resolve_options(embedding_options, mode="global_restrained")
        anchors = {idx: pt for m in mappings.values() for idx, pt in m.position_map.items()}
        report["preflight"] = (
            template_preflight(Chem.AddHs(rd_mol), pp_mol, anchors, resolved) if anchors else None
        )
    return report


def generate_conformer_from_template(
    biln: str,
    template_id: str = None,
    scaffold_mappings: dict = None,
    no_hydrogens: bool = True,
    is_protonated: bool = True,
    ph_value: float = 7.4,
    db_name: str = "pepedit",
    owner_id: str | None = None,
    embed_params: dict | None = None,
    num_confs: int | None = None,
    mapping_ratios: List[Tuple[float, int]] | None = None,
    progress_callback: Callable[[dict[str, Any]], None] | None = None,
    report: Optional[dict] = None,
    embedding_options: dict | None = None,
    embed_log: EmbedLog | None = None,
):
    """Embed ``biln`` with backbone coordinates threaded from a stored template.

    ``report`` (optional) is filled with ``template_warnings``: unresolved slots,
    rejected backbone atoms and inconsistent breaks found while building the mapping.
    ``embed_params``, ``num_confs`` and ``mapping_ratios`` are legacy inputs mapped onto the
    options. Every embedding call is recorded in ``embed_log`` when given.

    The job runs the local rebuild (mode A, plan §4) by default (decision Q26, PR 13), with
    options resolved in mode ``local_rebuild``. ``embedding_options.template.template_mode =
    "global_restrained"`` runs mode B instead (options resolved in that mode). Mode A falls back to mode B when the
    rebuild plan routes there, or on a fragment failure with
    ``template.on_fragment_failure = "fallback_global"``. ``report`` then also carries
    ``rebuild_plan``, ``pipeline_mode``, ``local_rebuild`` (per-fragment summary),
    ``validation`` (final checks) and, when any, ``warnings``.

    A failed mode B job runs mode A once when the client sends
    ``template.fallback_to_local_rebuild = true`` explicitly (decision Q21). Neither fallback
    chains back.
    """
    legacy_inputs = {"embed_params": embed_params, "mapping_ratios": mapping_ratios, "num_confs": num_confs}
    resolved = resolve_options(embedding_options, mode="global_restrained", **legacy_inputs)
    resolved_a = (
        resolve_options(embedding_options, mode="local_rebuild", **legacy_inputs)
        if template_job_mode(resolved) == "local_rebuild" else None
    )
    fallback_to_a = resolved_a is None and local_rebuild_fallback_requested(resolved)
    started = resolved_a or resolved
    logger.info(
        f"Embedding options ({started.mode}, {started.fingerprint}): "
        f"{to_dict(started.options)['embedding']}"
    )
    _start_embed_log(embed_log, started)

    if progress_callback is not None:
        progress_callback({"stage": "setup", "message": "Setting up inputs"})

    ####### SETTING UP BILN MOLECULE ########
    logger.info("Setting up BILN molecule from sequence")
    rd_mol, pp_mol, pp_seq = get_molecule(biln, db_name=db_name, owner_id=owner_id)
    n_chains = pp_seq.s_chains["s_nChains"]

    if is_protonated:
        # --- Protonate before conformer generation ---
        logger.info("Protonating ROMol according to pH before conformer generation")
        if progress_callback is not None:
            progress_callback({"stage": "protonation", "message": "Protonating"})
        try:
            romol_protonated, protonated_smiles = protonate_romol_for_ph(
                rd_mol, ph_value=ph_value
            )
            rd_mol = romol_protonated
        except Exception as e:
            logger.warning(
                f"Protonation before conformer generation failed ({e}); "
                "falling back to non-protonated ROMol."
            )
        logger.info("Protonation step completed from generate_pdb")
        logger.info(f"Protonated SMILES: {protonated_smiles}")

    rd_mol = Chem.AddHs(rd_mol)
    Conformer.fix_hydrogen_atom_names(rd_mol)

    ####### SETTING UP TEMPLATES AND ATOM MAPPING ########
    logger.info("Setting up template atom mappings")
    if progress_callback is not None:
        progress_callback({"stage": "mapping", "message": "Building template atom mappings"})

    # Always filled (it only keeps what the mapping computes): the rebuild plan needs it, and the
    # template fit builds that plan for a plain mode-B job too.
    mapping_context: Dict[str, Any] = {}
    atom_mappings_by_chain, mapping_report = build_template_mapping(
        pp_mol=pp_mol,
        n_chains=n_chains,
        template_id=template_id,
        scaffold_mappings=scaffold_mappings,
        context=mapping_context,
    )
    template_warnings = mapping_report["warnings"]

    for msg in template_warnings:
        logger.warning(f"Template threading: {msg}")
    if report is not None:
        report["template_warnings"] = list(template_warnings)
        report["template_report"] = mapping_report
    if progress_callback is not None and template_warnings:
        progress_callback({
            "stage": "mapping",
            "message": f"Template mapping built with {len(template_warnings)} warning(s)",
            "warnings": list(template_warnings),
        })

    anchors: Dict[int, Point3D] = {
        idx: p for m in atom_mappings_by_chain.values() for idx, p in m.position_map.items()
    }

    ####### EMBEDDING ########
    rebuilt = None
    fit_state: Dict[str, Any] = {}      # the rebuild plan of the last mode-A run, reused by the fit
    if resolved_a is not None:
        rebuilt = _local_rebuild_job(
            rd_mol, pp_mol, mapping_context, anchors, resolved_a, resolved,
            report=report, embed_log=embed_log, progress_callback=progress_callback,
            fit_state=fit_state,
        )
    if rebuilt is not None:
        rd_mol, result = rebuilt, [0]
    else:
        if report is not None:
            report["pipeline_mode"] = "global_restrained"
        result = _embed_global_restrained(
            rd_mol, pp_mol, atom_mappings_by_chain, anchors, resolved,
            report=report, embed_log=embed_log, progress_callback=progress_callback,
            after_local_rebuild=resolved_a is not None,
        )
        if not result and fallback_to_a:
            # B -> A once (plan §5 Fallback); A never falls back to B again.
            # The client asked for mode B (template_mode), which would route the plan back to B.
            resolved_fb = resolve_options(
                _with_template_mode(embedding_options, "local_rebuild"), mode="local_rebuild", **legacy_inputs)
            _fallback_to_local(embed_log, resolved_fb)
            rebuilt = _local_rebuild_job(
                rd_mol, pp_mol, mapping_context, anchors, resolved_fb, resolved,
                report=report, embed_log=embed_log, progress_callback=progress_callback,
                after_global=True, fit_state=fit_state,
            )
            if rebuilt is not None:
                rd_mol, result = rebuilt, [0]

    if not result:
        logger.error("Embedding failed for all conformers.")
        if progress_callback is not None:
            progress_callback({"stage": "failed", "message": "Embedding failed"})
        return None, None

    _record_template_fit(
        rd_mol, pp_mol, mapping_context, fit_state.get("plan"), resolved,
        pipeline_mode="local_rebuild" if rebuilt is not None else "global_restrained",
        conf_id=rd_mol.GetConformers()[0].GetId(), report=report, embed_log=embed_log,
    )

    if no_hydrogens:
        logger.info("Removing hydrogens from the molecule")
        if progress_callback is not None:
            progress_callback({"stage": "post", "message": "Removing hydrogens"})
        rd_mol = Chem.RemoveHs(rd_mol)

    if progress_callback is not None:
        progress_callback({"stage": "finalize", "message": "Generating outputs"})

    # Generate and set molecular properties
    rd_mol = setup_molecular_properties(mol=rd_mol, biln=biln)

    # pdb_string = MolToPDBBlock(rd_mol)
    if progress_callback is not None:
        progress_callback({"stage": "success", "message": "Done"})
    return result, rd_mol or None


def _record_template_fit(
    rd_mol: Mol,
    pp_mol: Molecule,
    mapping_context: Dict[str, Any],
    plan: RebuildPlan | None,
    resolved: ResolvedOptions,
    *,
    pipeline_mode: str,
    conf_id: int,
    report: Optional[dict],
    embed_log: EmbedLog | None,
) -> None:
    """Per-residue fit of the delivered conformer on the template (template-viewer plan §2.3) in
    ``report["template_fit"]`` and the embed log. Reuses the mode-A plan when there is one, builds
    it otherwise (plain mode B). Never fails the job."""
    if report is None and embed_log is None:
        return
    try:
        if plan is None:
            plan = template_rebuild_plan(rd_mol, pp_mol, mapping_context, resolved)
        fit = template_fit(rd_mol, plan, pipeline_mode=pipeline_mode, conf_id=conf_id)
    except Exception as exc:  # noqa: BLE001 - the fit is additive; the conformer is still delivered
        logger.warning(f"Template fit failed: {exc}", exc_info=True)
        if embed_log is not None:
            embed_log.notice("template_fit_failed", error=str(exc))
        return
    if report is not None:
        report["template_fit"] = fit
    if embed_log is not None:
        embed_log.add(template_fit_log_entry(fit))


def _with_template_mode(embedding_options: dict | None, template_mode: str) -> dict:
    """``embedding_options`` with ``template.template_mode`` replaced (the input is not modified)."""
    options = dict(embedding_options or {})
    options["template"] = {**(options.get("template") or {}), "template_mode": template_mode}
    return options


def _fallback_to_global(
    embed_log: EmbedLog | None, resolved_b: ResolvedOptions, reason: str, **details: Any,
) -> None:
    logger.info(f"Local rebuild falls back to the global restrained mode ({reason})")
    if embed_log is not None:
        embed_log.fallback("local_rebuild", "global_restrained", reason)
        embed_log.notice(
            "fallback_options", mode=resolved_b.mode, fingerprint=resolved_b.fingerprint,
            embedding=to_dict(resolved_b.options)["embedding"], **details,
        )


def _fallback_to_local(embed_log: EmbedLog | None, resolved_a: ResolvedOptions) -> None:
    logger.info("Global restrained mode failed; falling back to the local rebuild mode")
    if embed_log is not None:
        embed_log.fallback("global_restrained", "local_rebuild", "global_restrained_failed")
        embed_log.notice(
            "fallback_options", mode=resolved_a.mode, fingerprint=resolved_a.fingerprint,
            embedding=to_dict(resolved_a.options)["embedding"],
        )


def _local_rebuild_job(
    rd_mol: Mol,
    pp_mol: Molecule,
    mapping_context: Dict[str, Any],
    anchors: Dict[int, Point3D],
    resolved_a: ResolvedOptions,
    resolved_b: ResolvedOptions,
    *,
    report: Optional[dict],
    embed_log: EmbedLog | None,
    progress_callback: Callable[[dict[str, Any]], None] | None,
    after_global: bool = False,
    fit_state: Optional[Dict[str, Any]] = None,
) -> Mol | None:
    """Mode A for a template job (plan §4.1). Returns the rebuilt molecule (same atoms as
    ``rd_mol``, one conformer in the template frame), or ``None`` when the job must run mode B
    (plan routing, or ``on_fragment_failure="fallback_global"``).

    ``after_global``: A runs as the fallback of B and never falls back to B again; a plan
    routed to B then returns ``None`` (the job fails) and a fragment failure is raised."""
    if progress_callback is not None:
        progress_callback({"stage": "planning", "message": "Building the local rebuild plan"})
    plan = template_rebuild_plan(rd_mol, pp_mol, mapping_context, resolved_a)
    if fit_state is not None:
        fit_state["plan"] = plan
    plan_dict = plan.to_dict()
    if report is not None:
        report["rebuild_plan"] = plan_dict
    if embed_log is not None:
        embed_log.add({
            "type": "rebuild_plan",
            **{k: plan_dict[k] for k in ("mode", "route_reasons", "blocking", "n_residues", "n_targets",
                                         "counts", "rebuild_fraction", "errors", "warnings")},
            "fragments": [
                {k: f[k] for k in ("fragment_id", "residues", "targets", "n_anchors", "synthetic_caps")}
                for f in plan_dict["fragments"]
            ],
        })
    if plan.mode != "local_rebuild":
        if after_global:
            if embed_log is not None:
                embed_log.notice("fallback_not_chained", from_mode="local_rebuild", to="global_restrained",
                                 reason="rebuild_plan_routing", route_reasons=plan.route_reasons)
            return None
        _fallback_to_global(embed_log, resolved_b, "rebuild_plan_routing", route_reasons=plan.route_reasons)
        return None

    preflight = template_preflight(rd_mol, pp_mol, anchors, resolved_a)
    if report is not None:
        report["preflight"] = preflight
    if embed_log is not None:
        embed_log.add({"type": "preflight", **preflight})
    if progress_callback is not None:
        progress_callback({
            "stage": "embedding", "pipeline_mode": "local_rebuild",
            "message": f"Rebuilding {plan_dict['n_targets']} residue(s) in {len(plan.fragments)} fragment(s)",
        })
    try:
        result = run_local_rebuild(
            rd_mol, plan, resolved_a, force_trans_amides=preflight["force_trans_amides"],
            embed_log=embed_log, progress=progress_callback,
        )
    except FragmentRebuildError as exc:
        if embed_log is not None:
            embed_log.add({"type": "fragment_failure", "fragment_id": exc.fragment_id, "reason": exc.reason,
                           "message": str(exc), "details": exc.details})
        if resolved_a.options.template.on_fragment_failure == "fallback_global":
            if after_global:
                if embed_log is not None:
                    embed_log.notice("fallback_not_chained", from_mode="local_rebuild", to="global_restrained",
                                     reason="fragment_failure", fragment_id=exc.fragment_id)
                raise
            _fallback_to_global(embed_log, resolved_b, "fragment_failure",
                                fragment_id=exc.fragment_id, failure=exc.reason)
            return None
        raise
    if report is not None:
        report["pipeline_mode"] = "local_rebuild"
        report["local_rebuild"] = result.summary()
        report["validation"] = result.validation
        if result.warnings:
            report["warnings"] = list(result.warnings)
    return result.mol


def _embed_global_restrained(
    rd_mol: Mol,
    pp_mol: Molecule,
    atom_mappings_by_chain: Dict[int, AtomMapping],
    anchors: Dict[int, Point3D],
    resolved: ResolvedOptions,
    *,
    report: Optional[dict],
    embed_log: EmbedLog | None,
    progress_callback: Callable[[dict[str, Any]], None] | None,
    after_local_rebuild: bool = False,
):
    """Mode B (plan §5) on ``rd_mol`` in place; returns the conformer ids (empty on failure).
    ``after_local_rebuild``: B runs as the fallback of A and never falls back to A again."""
    emb = resolved.options.embedding
    logger.info("Starting embedding process")
    if progress_callback is not None:
        progress_callback({"stage": "embedding", "message": "Starting iterative embedding"})
    schedule = [tuple(pair) for pair in emb.attempt_schedule]
    tpl_opts = resolved.options.template

    # Pre-flight checks (also returned by the mapping dry run) and resolved settings.
    preflight = template_preflight(rd_mol, pp_mol, anchors, resolved)
    force_trans = preflight["force_trans_amides"]
    if report is not None:
        report["preflight"] = preflight
    if embed_log is not None:
        embed_log.add({"type": "preflight", **preflight})
    timeout_s = _resolve_timeout(resolved, rd_mol, embed_log)

    # Template-consistent (or tolerance) bounds; RDKit's bounds API always forces trans
    # amides, so they are skipped when the template has a cis peptide bond.
    bounds_mat = None
    use_tolerance = tpl_opts.restraint_mode == "bounds_tolerance"
    if anchors and (tpl_opts.template_bounds or use_tolerance):
        if not force_trans:
            if embed_log is not None:
                embed_log.notice("template_bounds_skipped", reason="cis peptide bond in the template")
        else:
            tolerances = (
                [tpl_opts.bounds_tolerance * f for f in (1, 2, 4)] + [None] if use_tolerance else [None]
            )
            for tol in tolerances:
                bounds_mat, info = template_bounds(
                    rd_mol, anchors, tolerance=tol,
                    use_macrocycle_14config=preflight["use_macrocycle_14config"],
                )
                if embed_log is not None:
                    embed_log.notice("template_bounds", **info)
                if bounds_mat is not None:
                    break
            use_tolerance = use_tolerance and bounds_mat is not None and info["tolerance"] is not None
    elif use_tolerance and embed_log is not None:
        embed_log.notice("restraint_mode_fallback", restraint_mode="coordmap", reason="no anchors")
    if tpl_opts.restraint_mode == "bounds_tolerance" and not use_tolerance and embed_log is not None and anchors:
        embed_log.notice("restraint_mode_fallback", restraint_mode="coordmap",
                         reason="tolerance bounds unavailable (cis template or smoothing failure)")

    runtime = _embedding_runtime(
        resolved, embed_log, timeout_s=timeout_s, force_trans_amides=force_trans, bounds_mat=bounds_mat,
    )
    if tpl_opts.reject_stereo_mismatch:
        reference_stereo = graph_stereo(rd_mol)

        def _stereo_ok(mol, conf_id):
            wrong = stereo_mismatches(mol, reference_stereo, conf_id)
            return {"reason": "stereo_mismatch", "centres": wrong} if wrong else None

        runtime["accept"] = _stereo_ok

    # coord_maps list to drive iterative embedding, centred at the origin (the result is
    # superposed back onto the template frame below).
    coord_maps = center_coord_maps(
        [m.position_map for m in atom_mappings_by_chain.values() if m.position_map]
    )

    if coord_maps and not use_tolerance:
        result = embed_with_iterative_coordmap(
            rd_mol,
            coord_maps,
            mapping_ratios=schedule,
            numConfs=emb.num_conformers,
            progress_callback=progress_callback,
            **runtime,
        )
    else:
        # Tolerance bounds only (the template geometry is in the bounds matrix), or every
        # template position is masked/unresolved: embedding without coordMap.
        if not coord_maps:
            logger.info("No template anchors; embedding without coordinate constraints.")
        result = iterative_embed(
            rd_mol,
            None,
            mapping_ratios=schedule,
            numConfs=emb.num_conformers,
            progress_callback=progress_callback,
            **runtime,
        )

    if not result and tpl_opts.fallback_to_local_rebuild and embed_log is not None and not after_local_rebuild:
        # The B -> A fallback runs only when the client asks for it (decision Q21).
        if resolved.sources.get("template.fallback_to_local_rebuild") != "user":
            embed_log.notice("fallback_skipped", to="local_rebuild", reason="not_requested")

    if not result:
        return result

    # Superpose the result on the template frame (no-op without anchors).
    if atom_mappings_by_chain:
        ref_points = [
            pair
            for chain_idx in sorted(atom_mappings_by_chain)
            for pair in atom_mappings_by_chain[chain_idx].ref_points
        ]
        for conf_id, rms in enumerate(align_conformers_to_points(rd_mol, ref_points)):
            logger.info(f"RMSD after alignment (confId={conf_id}): {rms:.3f} Å")
    return result


if __name__ == "__main__":

    # Start the Sequence object
    biln = "N-Iva-F-D-I-meT-N-A-L-W-Y-Aib-K"
    helm = "PEPTIDE1{C.A.A.A.C}$PEPTIDE1,PEPTIDE1,1:R3-5:R3$$$V2.0"
    fasta = "CAAAC"

    # Converter
    helm = Converter(biln=biln)
    helm.get_helm()

    seq = _make_sequence(biln)

    # # Loop wit the included monomers
    mm_list = seq.s_monomers
    for i, monomer in enumerate(mm_list):
        mon = monomer["m_romol"]

    # Generate the RDKit object
    mol = Molecule(seq)
    romol = mol.get_molecule(fmt="ROMol")

    Chem.MolToSmiles(romol)

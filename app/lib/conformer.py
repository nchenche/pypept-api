from dataclasses import dataclass, field
from typing import List, Dict, Tuple, Optional, Callable, Any
import random
from rdkit import Chem
from rdkit.Chem import rdMolTransforms
from rdkit.Geometry import Point3D
import numpy as np

from pypeptdb.core.sequence import Sequence, correct_pdb_atoms
from pypeptdb.core.molecule import Molecule
from pypeptdb.core.conformer import Conformer

from app.lib.embedding.failures import EmbedLog
from app.lib.embedding.params import build_embed_params, etkdgv3_defaults
from app.lib.embedding.runner import EmbedCallContext, run_embed_call
from app.lib.embedding.schedule import (
    DEFAULT_COORDMAP_SCHEDULE,
    DEFAULT_ITERATIVE_SCHEDULE,
    AcceptCheck,
    DebugSettings,
    ParamsFactory,
    SeedSource,
    embed_with_coord_maps,
    embed_without_coord_map,
    legacy_seed,
    mutating_params_factory,
)

from pypeptdb.log import get_logger
logger = get_logger(__name__)


@dataclass
class AtomMapping:
    position_map: Dict[int, Point3D]
    index_map: List[Tuple[int, int]]
    # (designed atom index, template coordinates) pairs used for superposition when
    # the template is described by coordinates only (slot-based threading).
    ref_points: List[Tuple[int, Point3D]] = field(default_factory=list)
    
@dataclass
class ScaffoldMapping:
    enabled: bool
    chain_id: str                # template PDB chain ID
    start: int                  # template author residue number (inclusive)
    end: int                    # template author residue number (inclusive)
    offset: int                 # BILN/pypept residue offset (same semantic as before)
    manual_masks: List[int]      # 0-based indices into templateResidues to *skip*
    seq_idx: Optional[int] = None  # 0-based BILN chain index this mapping applies to
    start_icode: Optional[str] = None  # insertion code of the start slot (None: first slot with `start`)
    end_icode: Optional[str] = None    # insertion code of the end slot (None: last slot with `end`)


# reference angles for L-amino acids
PHI_PSI_DICT = {
    "H": (-57,  -47),       # Alpha Helix
    "E": (-120.0, 120.0),   # Beta Sheet (Antiparallel/Pleated)
    "-": (None,   None),    # Coil
}


# Cysteine is the only standard amino acid where the CIP→L/D mapping is
# inverted (S→D, R→L) because the sulfur side-chain has higher priority
# than the carbonyl carbon, swapping the CIP assignment relative to all
# other amino acids.
_CIP_INVERTED_ANALOGS = frozenset({"C", "Cys"})


def assign_chirality_cip(
    monomer_mol: Chem.Mol,
    backbone_indices: dict,
    natural_analog: str | None = None,
) -> str:
    """Assign L or D chirality to an amino acid using CIP R/S on the CA atom.

    Rules (standard biochemistry convention):
        * **S at CA → L-amino acid** (except Cys → D)
        * **R at CA → D-amino acid** (except Cys → L)

    The exception exists because Cysteine's sulfur side-chain outranks the
    carbonyl carbon in CIP priority, inverting the R/S label relative to
    the L/D convention.

    This function works on the **monomer's own ROMol** (``monomer['m_romol']``)
    so it does not require a 3-D conformer of the full peptide — RDKit
    determines CIP from the stored stereochemistry (wedge bonds / ``@``/``@@``
    in SMILES).

    Args:
        monomer_mol: RDKit Mol of the individual monomer (from ``m_romol``).
        backbone_indices: Dict with at least ``'CA'`` key (0-based index
            **within the monomer mol**, not the combined peptide).
        natural_analog: One-letter code or three-letter abbreviation of the
            natural amino acid analog (e.g. ``"C"``, ``"Cys"``).  Used to
            decide whether the CIP→L/D mapping is inverted.

    Returns:
        ``"L"``, ``"D"``, or ``"achiral"`` (glycine / no stereo detected).
    """
    idx_ca = backbone_indices.get("CA")
    if idx_ca is None:
        return "achiral"

    # Assign CIP codes to the molecule (non-destructive).
    try:
        Chem.AssignStereochemistry(monomer_mol, cleanIt=True, force=True)
    except Exception:
        return "achiral"

    atom = monomer_mol.GetAtomWithIdx(idx_ca)
    cip = atom.GetPropsAsDict().get("_CIPCode")  # "R", "S", or absent

    if cip is None:
        return "achiral"

    inverted = natural_analog in _CIP_INVERTED_ANALOGS

    if cip == "S":
        return "D" if inverted else "L"
    elif cip == "R":
        return "L" if inverted else "D"
    else:
        return "achiral"

def embed_with_iterative_coordmap(
    rd_mol: Chem.Mol,
    coord_maps: dict | List[Dict[int, Point3D]],
    *,
    parameters: Chem.rdDistGeom.EmbedParameters | None = None,
    default_params: Chem.rdDistGeom.EmbedParameters | None = None,
    mapping_ratios: List[Tuple[float, int]] | None = None,
    numConfs: int = 1,
    progress_callback: Callable[[dict[str, Any]], None] | None = None,
    params_factory: ParamsFactory | None = None,
    embed_log: EmbedLog | None = None,
    pipeline_mode: str = "global_restrained",
    seed_source: SeedSource = legacy_seed,
    time_budget_s: float | None = None,
    debug: DebugSettings | None = None,
    bounds_hash: str | None = None,
    accept: AcceptCheck | None = None,
) -> bool:
    """
    Iteratively try to embed `rd_mol` using partial coordMaps.
    When `numConfs > 1`, EmbedMultipleConfs is used and success is determined
    by the number of conformers returned.

    ``params_factory`` builds a fresh parameter object per call; without it, ``parameters``
    (or ``default_params``) is mutated per attempt as before. Every call is recorded in
    ``embed_log`` when given. See :mod:`app.lib.embedding.schedule`.

    Returns True on the first successful embedding, False otherwise.
    """
    if rd_mol is None:
        raise ValueError("rd_mol is required")

    if coord_maps is None:
        raise ValueError("coord_maps is required")

    # Always treat coord_maps as a list for uniform processing
    if isinstance(coord_maps, dict):
        coord_maps = [coord_maps]

    if not coord_maps or not all(len(cmap) for cmap in coord_maps):
        raise ValueError("coord_maps must contain at least one non-empty mapping")

    make_params = params_factory or mutating_params_factory(
        parameters or default_params or build_embed_params(etkdgv3_defaults())
    )
    return embed_with_coord_maps(
        rd_mol,
        coord_maps,
        make_params=make_params,
        schedule=mapping_ratios or DEFAULT_COORDMAP_SCHEDULE,
        num_confs=numConfs,
        ctx_base=EmbedCallContext(mode=pipeline_mode, bounds_hash=bounds_hash),
        log=embed_log,
        progress=progress_callback,
        seed_source=seed_source,
        time_budget_s=time_budget_s,
        debug=debug,
        accept=accept,
    )


def iterative_embed(
    rd_mol: Chem.Mol,
    coord_maps: dict | List[Dict[int, Point3D]] | None = None,
    *,
    parameters: Chem.rdDistGeom.EmbedParameters | None = None,
    default_params: Chem.rdDistGeom.EmbedParameters | None = None,
    mapping_ratios: List[Tuple[float, int]] | None = None,
    numConfs: int = 1,
    progress_callback: Callable[[dict[str, Any]], None] | None = None,
    params_factory: ParamsFactory | None = None,
    embed_log: EmbedLog | None = None,
    pipeline_mode: str = "no_template",
    seed_source: SeedSource = legacy_seed,
    time_budget_s: float | None = None,
    debug: DebugSettings | None = None,
    bounds_hash: str | None = None,
    accept: AcceptCheck | None = None,
) -> bool:
    """
    Try to embed `rd_mol`.

    If `coord_maps` is provided (dict or list of dicts), iteratively try embedding using
    partial coordMaps according to `mapping_ratios`.

    If `coord_maps` is None or empty, embed without coordMap, retrying with random seeds.

    When `numConfs > 1`, EmbedMultipleConfs is used and success is determined by the
    number of conformers returned. Extra keyword arguments as in
    :func:`embed_with_iterative_coordmap`.
    """
    if rd_mol is None:
        raise ValueError("rd_mol is required")

    # Normalize coord_maps into a list (or None); empty dicts/lists mean "no coord map".
    if isinstance(coord_maps, dict):
        coord_maps = [coord_maps]
    if coord_maps is not None:
        coord_maps = [c for c in coord_maps if c] or None

    make_params = params_factory or mutating_params_factory(
        parameters or default_params or build_embed_params(etkdgv3_defaults())
    )
    common = dict(
        make_params=make_params,
        schedule=mapping_ratios or DEFAULT_ITERATIVE_SCHEDULE,
        num_confs=numConfs,
        ctx_base=EmbedCallContext(mode=pipeline_mode, bounds_hash=bounds_hash),
        log=embed_log,
        progress=progress_callback,
        seed_source=seed_source,
        time_budget_s=time_budget_s,
        debug=debug,
        accept=accept,
    )
    if coord_maps is None:
        return embed_without_coord_map(rd_mol, **common)
    return embed_with_coord_maps(rd_mol, coord_maps, **common)

def _find_backbone_indices(mol: Chem.Mol, offset: int=0) -> Dict[str, Optional[int]]:
    """
    Return a dict with backbone atom indices for one residue:
    {'N': iN, 'CA': iCA, 'C': iC, 'O': iO, 'OXT': iOXT or None}
    If residue isn't an amino acid, returns {}.
    """
    # Match N-CA-C(=O) core with labeled atoms
    patt = Chem.MolFromSmarts("[N:1]-[C:2]-[C:3](=[O:4])")
    m = mol.GetSubstructMatch(patt)
    if not m:
        return {}
    iN, iCA, iC, iOcarbonyl = m  # mapped order in pattern
    return {"N": iN + offset, "CA": iCA + offset, "C": iC + offset, "O": iOcarbonyl + offset}

def get_backbones(molecule: Molecule, rd_mol: Chem.Mol=None, add_chirality: bool=False) -> Dict[int, List[Tuple[int,...]]]:
    """ Get backbone atom indices for each chain in the molecule. If template_offsets is provided,
        adjust the backbone atom indices accordingly.
        
        Given a template offset of 2 for chain 0, and backbone residues:
            Chain 0: [res0, res1, res2, res3, res4]
        Then the adjusted backbone for chain 0 will be:
            [res2, res3, res4]

    Args:
        molecule (Molecule): _pypept Molecule object
        template_offsets (List[int], optional): List of residue offsets corresponding to template fragments. Defaults to None.

    Returns:
        Dict[int, List[Tuple[int,...]]]: Dictionary mapping chain IDs to lists of backbone atom index tuples
        {0: [{'N': 0, 'CA': 4, 'C': 5, 'O': 6}, ...], 1: [...], ...}
    """
    backbone_by_chain = {}
    for monomer in molecule.monomers:
        chain_id = monomer['m_chainID']        
        if chain_id not in backbone_by_chain:
            backbone_by_chain[chain_id] = []

        bb_atoms = {}
        if monomer['m_type'] == "aa":
            bb_atoms = _find_backbone_indices(monomer['m_romol'], offset=monomer['offset'])
            if add_chirality:
                # CIP-based chirality: use R/S on backbone CA of the
                # monomer's own ROMol (no 3-D conformer needed).
                bb_local = _find_backbone_indices(monomer['m_romol'], offset=0)
                natural_analog = monomer.get('natural_analog')
                chirality = assign_chirality_cip(
                    monomer['m_romol'], bb_local, natural_analog,
                )
                # Fall back to abbreviation heuristic only if CIP is
                # indeterminate (missing stereo on CA, etc.).  For
                # truly achiral residues such as glycine, the "d"
                # prefix test will be False and chirality stays
                # "achiral"; get_phi_psi() treats that as L-like.
                if chirality == "achiral":
                    monomer_symbol = monomer['m_abbr']
                    if len(monomer_symbol) == 2 and monomer_symbol[0] == "d":
                        chirality = "D"
                bb_atoms['chirality'] = chirality
                bb_atoms['residx'] = monomer['res-idx']
        backbone_by_chain[chain_id].append(bb_atoms)
    return backbone_by_chain

def get_phi_psi(label: str, chirality: str):
    """Return target (phi, psi) angles for a residue.

    ``PHI_PSI_DICT`` stores reference angles for **L**-amino acids.
    D-amino acids are mirrored through the Ramachandran-plot origin
    (``-phi, -psi``).  Achiral residues (e.g. glycine) are given
    L-like angles — this is safe because glycine has no chiral centre
    so L/D is meaningless, and L-like angles are a reasonable coarse
    initialiser for the subsequent energy minimisation.
    """
    base = PHI_PSI_DICT.get(label, (None, None))
    if base[0] is None:
        return base
    phi_L, psi_L = base
    if chirality in ("L", "achiral"):
        return phi_L, psi_L
    elif chirality == "D":
        # mirror through origin in the Ramachandran plot
        return -phi_L, -psi_L
    else:
        # unknown/other: treat as coil
        return (None, None)

def _has_3d_conformer(mol: Chem.Mol) -> bool:
    """True when ``mol`` has a conformer with real 3D coordinates (not a flat 2D depiction)."""
    if mol.GetNumConformers() == 0:
        return False
    conf = mol.GetConformer()
    if not conf.Is3D():
        return False
    return float(np.ptp(conf.GetPositions()[:, 2])) > 1e-3


def preset_backbone_dihedrals(mol: Chem.Mol, backbone: Dict, dssp: List[str], *, embed_log: EmbedLog | None = None):
    # The BILN molecule from pypeptdb carries a 2D depiction (z = 0) when it was not replaced
    # (no protonation, or protonation failed). Dihedrals set on it give anchors with depiction
    # geometry (N-CA-C ~120°, bonds ~1.5 Å) that the coordMap would then impose: drop it and
    # pregenerate a 3D conformer, as when there is none.
    if mol.GetNumConformers() and not _has_3d_conformer(mol):
        logger.info("Starting conformer is a flat 2D depiction; generating a 3D one instead.")
        if embed_log is not None:
            embed_log.notice("ss_preset_flat_conformer", n_atoms=mol.GetNumAtoms())
        mol.RemoveAllConformers()
    try:
        logger.info("Accessing existing conformer...")
        conf = mol.GetConformer()
        logger.info(f"Existing conformer accessed: ID {conf.GetId()}")
    except Exception:
        logger.info("No existing conformer found, generating a new one...")
        # Generate a starting conformation if none exists
        params = build_embed_params(
            etkdgv3_defaults(use_random_coords=True), seed=random.randrange(1, 2**31)
        )
        run_embed_call(mol, params, ctx=EmbedCallContext(mode="no_template", stage="ss_preset"), log=embed_log)
        try:
            conf = mol.GetConformer()
            logger.info(f"New conformer generated: ID {conf.GetId()}")
        except Exception:
            logger.error("Failed to generate a conformer: no conformer found after embedding.")
            raise ValueError("Molecule has no conformer to set dihedrals on")

    n = len(backbone)
    if isinstance(dssp, str):
        dssp = list(dssp)
    if n != len(dssp):
        raise ValueError("Length of backbone and DSSP must match")

    def bond_in_ring(idx1, idx2):
        bond = mol.GetBondBetweenAtoms(idx1, idx2)
        return bond is not None and bond.IsInRing()

    # Iterate once through the backbone to set Phi, Psi, and Omega
    for i in range(n):
        if not backbone[i]: continue
        
        # 1. Set PHI (φ) for residue i (requires i-1)
        # Definition: C(i-1) - N(i) - CA(i) - C(i)
        if i > 0 and backbone[i-1]:
            prev = backbone[i-1]
            curr = backbone[i]
            
            # Get target angles
            code = dssp[i]
            chirality = curr.get("chirality", "L")
            phi_tgt, _ = get_phi_psi(code, chirality)
            
            # Skip if coil or if a ring constrains the N-CA bond.
            # Proline's pyrrolidine ring includes N-CA, fixing φ near
            # -60°; the energy minimiser handles that constraint, so we
            # leave φ untouched here.
            if phi_tgt is not None and not bond_in_ring(curr["N"], curr["CA"]):
                try:
                    rdMolTransforms.SetDihedralDeg(
                        conf,
                        prev["C"], curr["N"], curr["CA"], curr["C"],
                        float(phi_tgt)
                    )
                except ValueError:
                    pass

        # 2. Set PSI (ψ) for residue i (requires i+1)
        # Definition: N(i) - CA(i) - C(i) - N(i+1)
        if i < n - 1 and backbone[i+1]:
            curr = backbone[i]
            next_res = backbone[i+1]
            
            code = dssp[i]
            chirality = curr.get("chirality", "L")
            _, psi_tgt = get_phi_psi(code, chirality)

            # Skip if coil or if a ring constrains the CA-C bond.
            # (Proline's ring does NOT include CA-C, so ψ is freely
            # set here for proline.  This guard catches unusual ring
            # systems in non-natural amino acids.)
            if psi_tgt is not None and not bond_in_ring(curr["CA"], curr["C"]):
                try:
                    rdMolTransforms.SetDihedralDeg(
                        conf,
                        curr["N"], curr["CA"], curr["C"], next_res["N"],
                        float(psi_tgt)
                    )
                except ValueError:
                    pass
            
            # 3. Set OMEGA (ω) between i and i+1
            # Definition: CA(i) - C(i) - N(i+1) - CA(i+1)
            # Default: 180° (trans peptide bond).  ~5 % of Xaa-Pro
            # peptide bonds are cis (ω ≈ 0°), but we use trans as a
            # coarse initialiser; the energy minimiser can flip if
            # the force field favours cis.
            try:
                rdMolTransforms.SetDihedralDeg(
                    conf,
                    curr["CA"], curr["C"], next_res["N"], next_res["CA"],
                    180.0
                )
            except ValueError:
                pass
    return mol

def get_mappings(scaffold_mappings: List) -> List[ScaffoldMapping]:
    mapping_objs = []
    for mapping in scaffold_mappings:
        seq_idx = mapping.get("seq_idx", mapping.get("seqIdx"))
        scaffold_mapping_obj = ScaffoldMapping(
            enabled=mapping["enabled"],
            chain_id=mapping["chain_id"],
            start=mapping["start"],
            end=mapping["end"],
            offset=mapping["offset"],
            manual_masks=mapping["manual_masks"],
            seq_idx=int(seq_idx) if seq_idx is not None else None,
            start_icode=mapping.get("start_icode"),
            end_icode=mapping.get("end_icode"),
        )
        mapping_objs.append(scaffold_mapping_obj)
    return mapping_objs


def assign_mapping_chains(enabled: List[ScaffoldMapping], n_chains: int) -> List[int]:
    """BILN chain index for each enabled mapping.

    Uses ``seq_idx`` when every enabled mapping provides it; payloads without it
    (older clients/jobs) keep the historical behaviour: k-th enabled mapping -> chain k.
    """
    if enabled and all(sm.seq_idx is not None for sm in enabled):
        indices = [int(sm.seq_idx) for sm in enabled]
        if len(set(indices)) != len(indices):
            raise ValueError("Several scaffold mappings target the same BILN chain.")
        for idx in indices:
            if not 0 <= idx < n_chains:
                raise ValueError(
                    f"Scaffold mapping targets BILN chain {idx}, but the sequence has {n_chains} chain(s)."
                )
        return indices
    return list(range(len(enabled)))


def build_slot_mapping(
    backbone_chain: List[Dict[str, Any]],
    slot_backbones: List[Dict[str, Any]],
    manual_masks: List[int],
) -> Tuple[AtomMapping, List[Dict[str, Any]]]:
    """Pair designed backbone atoms with template slot coordinates by position.

    Position ``j`` pairs the j-th designed monomer (after offset) with the j-th
    template slot. Masked positions, non-amino-acid monomers and template slots
    without validated coordinates (unresolved residues) are left unconstrained.

    Returns the atom mapping and one record per template slot::

        {"index", "resid", "icode", "resname", "status", "anchors",
         "template_chirality", "designed_chirality", "issues": [{code, severity, message}]}

    ``status`` is one of ``constrained``, ``partial`` (some backbone atoms dropped),
    ``unconstrained`` (no usable coordinates), ``unresolved``, ``masked``,
    ``not_amino_acid`` (designed monomer without alpha backbone) or ``beyond_design``.
    """
    cmap: Dict[int, Point3D] = {}
    ref_points: List[Tuple[int, Point3D]] = []
    masks = set(manual_masks or [])
    positions: List[Dict[str, Any]] = []

    for j, slot in enumerate(slot_backbones):
        label = f"{slot.get('resname') or '?'}{slot['resid']}{slot.get('icode') or ''}"
        bb_atom = backbone_chain[j] if j < len(backbone_chain) else None
        record: Dict[str, Any] = {
            "index": j,
            "resid": slot["resid"],
            "icode": slot.get("icode") or "",
            "resname": slot.get("resname"),
            "status": "constrained",
            "anchors": 0,
            "template_chirality": slot.get("chirality"),
            "designed_chirality": (bb_atom or {}).get("chirality"),
            "issues": [],
        }
        positions.append(record)

        if bb_atom is None:
            record["status"] = "beyond_design"
            continue
        if j in masks:
            record["status"] = "masked"
            continue
        if not bb_atom:
            record["status"] = "not_amino_acid"
            record["issues"].append({
                "code": "designed_not_amino_acid", "severity": "info",
                "message": f"Template {label}: the designed monomer here has no alpha-amino-acid backbone; not constrained.",
            })
            continue

        record["issues"].extend(slot.get("issues") or [])
        if not slot.get("observed", True):
            record["status"] = "unresolved"
            continue
        atoms = slot.get("atoms") or {}
        for name in ("N", "CA", "C", "O"):
            atom_idx = bb_atom.get(name)
            xyz = atoms.get(name)
            if atom_idx is None or xyz is None:
                continue
            p = Point3D(*xyz)
            cmap[int(atom_idx)] = p
            ref_points.append((int(atom_idx), p))
            record["anchors"] += 1
        if record["anchors"] == 0:
            record["status"] = "unconstrained"
            continue
        if record["anchors"] < 4:
            record["status"] = "partial"

        t_chir, d_chir = record["template_chirality"], record["designed_chirality"]
        if t_chir in ("L", "D") and d_chir in ("L", "D") and t_chir != d_chir:
            record["issues"].append({
                "code": "chirality_mismatch", "severity": "warning",
                "message": (
                    f"Template {label} is {t_chir} but the designed residue is {d_chir}: "
                    f"its backbone is constrained to a {t_chir}-residue geometry."
                ),
            })

    constrained = {r["index"] for r in positions if r["anchors"] > 0}
    for r in positions:
        j = r["index"]
        if j in constrained and j - 1 in constrained and slot_backbones[j].get("break_before"):
            prev = slot_backbones[j - 1]
            r["issues"].append({
                "code": "break_between_mapped", "severity": "error",
                "message": (
                    f"Template backbone break between residues {prev['resid']}{prev.get('icode') or ''} "
                    f"and {r['resid']}{r['icode']} while the designed residues are bonded; "
                    "the constraints are geometrically inconsistent (mask one of them)."
                ),
            })

    return AtomMapping(position_map=cmap, index_map=[], ref_points=ref_points), positions


def set_atom_mapping_from_slots(
    backbone_chain: List[Dict[str, Any]],
    slot_backbones: List[Dict[str, Any]],
    manual_masks: List[int],
) -> Tuple[AtomMapping, List[str]]:
    """``build_slot_mapping`` returning only the warning/error messages."""
    mapping, positions = build_slot_mapping(backbone_chain, slot_backbones, manual_masks)
    warnings = [
        i["message"] for r in positions for i in r["issues"] if i["severity"] in ("warning", "error")
    ]
    return mapping, warnings


def center_coord_maps(
    coord_maps: List[Dict[int, Point3D]],
) -> List[Dict[int, Point3D]]:
    """Translate coordMaps so that the centroid of all their anchors sits at the origin.

    RDKit draws random starting coordinates in a box around the origin. Anchors far from
    it (e.g. a peptide taken from a large complex, ~190 Å away for 8FLQ) make the first
    minimization fail at every attempt. One translation is shared by all maps, so their
    relative placement is kept; superpose the embedded conformers back onto the template
    afterwards with :func:`align_conformers_to_points`.
    """
    points = [p for cmap in coord_maps for p in cmap.values()]
    if not points:
        return [dict(cmap) for cmap in coord_maps]
    cx = sum(p.x for p in points) / len(points)
    cy = sum(p.y for p in points) / len(points)
    cz = sum(p.z for p in points) / len(points)
    return [
        {idx: Point3D(p.x - cx, p.y - cy, p.z - cz) for idx, p in cmap.items()}
        for cmap in coord_maps
    ]


def align_conformers_to_points(
    mol: Chem.Mol,
    ref_points: List[Tuple[int, Point3D]],
) -> List[float]:
    """Rigidly superimpose every conformer onto template coordinates.

    Equivalent to ``AlignMol`` with an atom map, but the reference is a list of
    coordinates, so the template never needs to be an RDKit molecule.
    Returns the RMSD (Å) per conformer.
    """
    from rdkit.Numerics import rdAlignment

    if len(ref_points) < 3:
        return []
    ref = np.array([[p.x, p.y, p.z] for _, p in ref_points], dtype=float)
    rmsds: List[float] = []
    for conf in mol.GetConformers():
        probe = np.array(
            [list(conf.GetAtomPosition(idx)) for idx, _ in ref_points], dtype=float
        )
        _ssd, transform = rdAlignment.GetAlignmentTransform(ref, probe)
        rdMolTransforms.TransformConformer(conf, transform)
        moved = np.array(
            [list(conf.GetAtomPosition(idx)) for idx, _ in ref_points], dtype=float
        )
        rmsds.append(float(np.sqrt(((moved - ref) ** 2).sum(axis=1).mean())))
    return rmsds

def get_molecule(
    biln: str,
    *,
    db_name: str = "pepedit",
    owner_id: str | None = None,
) -> Chem.Mol:
    seq = Sequence(biln, db_name=db_name, owner_id=owner_id)
    seq = correct_pdb_atoms(seq, db_name=db_name, owner_id=owner_id)
    mol = Molecule(seq)
    romol = mol.get_molecule(fmt="ROMol")
    # romol = Chem.AddHs(romol)
    Conformer.fix_hydrogen_atom_names(romol)
    return romol, mol, seq

def set_offset_backbones(bb_by_chain: Dict[int, List[Tuple[int,...]]], offsets: List[int]):
    """ 
    """
    for i, _offset in enumerate(offsets):
        if i in bb_by_chain:
            bb_atoms = bb_by_chain[i]
            if len(bb_atoms) > _offset:
                bb_by_chain[i] = bb_atoms[_offset:]
            else:
                bb_by_chain[i] = []                    
    return bb_by_chain

def translate_fragments(mol, padding=10.0):
    frags = Chem.GetMolFrags(mol, asMols=False)
    if len(frags) <= 1:
        return
    
    conf = mol.GetConformer()
    current_offset = 0.0
    
    for i, atom_indices in enumerate(frags):
        # 1. Get positions for this fragment
        pos_list = [conf.GetAtomPosition(idx) for idx in atom_indices]
        coords = np.array([[p.x, p.y, p.z] for p in pos_list])
        
        # 2. Calculate the "width" of this fragment along the Y-axis
        y_min, y_max = coords[:, 1].min(), coords[:, 1].max()
        frag_width = y_max - y_min
        
        # 3. Calculate translation: 
        # Move fragment so its y_min starts at current_offset
        translation_y = current_offset - y_min
        
        for idx in atom_indices:
            p = conf.GetAtomPosition(idx)
            conf.SetAtomPosition(idx, Point3D(p.x, p.y + translation_y, p.z))
        
        # 4. Update offset for next fragment: width + gap
        current_offset += frag_width + padding

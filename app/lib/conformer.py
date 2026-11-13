import click
import matplotlib.pyplot as plt
from pathlib import Path
from dataclasses import dataclass, field
from datetime import datetime
from typing import List, Dict, Tuple, Optional, Callable, Any
import threading
import time
import random
from rdkit import Chem, DistanceGeometry
from rdkit.Chem import AllChem, rdMolTransforms
from rdkit.Chem.rdForceFieldHelpers import UFFGetMoleculeForceField
from rdkit.Chem import rdMolTransforms
from rdkit.Geometry import Point3D
import numpy as np

from copy import deepcopy
import requests

from pypeptdb.core.sequence import Sequence, correct_pdb_atoms
from pypeptdb.core.molecule import Molecule
from pypeptdb.core.conformer import Conformer

from app.config import Config
from app.prototypes import ROOT_PATH
from app.prototypes.lib.pdb_template import load_template_fragment_as_rdkit
from app.prototypes.map_pdbmol2res import compute_mcs_match


from pypeptdb.log import get_logger
logger = get_logger(__name__)

pdb_ref = ROOT_PATH / "data"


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

@dataclass
class Template:
    rdmol: Chem.Mol
    amap: Dict[int, int]
    pdb_block: str
    bb_atoms: Tuple[Tuple[int, ...], ...]
    conformer: Chem.Conformer
    bb_dihedrals: List[float] = None
    
@dataclass
class TemplateSpec:
    pdb_id: str
    chain_id: str
    residues: str
    offset: int = 0


# reference angles for L-amino acids
PHI_PSI_DICT = {
    "H": (-57,  -47),       # Alpha Helix
    "E": (-120.0, 120.0),   # Beta Sheet (Antiparallel/Pleated)
    "-": (None,   None),    # Coil
}


def get_vector(conf, idx_from, idx_to):
    p1 = conf.GetAtomPosition(idx_from)
    p2 = conf.GetAtomPosition(idx_to)
    return np.array([p2.x - p1.x, p2.y - p1.y, p2.z - p1.z])

def assign_chirality_geometric(mol, backbone_indices: dict, volume_ref: float=2.0, tol: float = 0.5):
    """
    Determines L vs D based on vector geometry around CA.

    .. deprecated::
        Prefer :func:`assign_chirality_cip` which uses RDKit's CIP R/S
        assignment and the standard CIP→L/D mapping rules.

    Args:
        mol: The RDKit molecule (with 3D conformer).
        backbone_indices: Dict with keys 'N', 'CA', 'C'.
        volume_ref: Scalar triple product value for a known L reference (same convention).
        tol: Threshold below which we treat geometry as distorted/achiral.

    Returns:
        (label, volume):
            label: 'L', 'D', 'Distorted', or 'NoSideChain'
            volume: scalar triple product.
    """
    if mol.GetNumConformers() == 0:
        res = AllChem.EmbedMolecule(mol, AllChem.ETKDGv2())
        if res != 0:
            return "NoConformer", 0.0

    conf = mol.GetConformer()

    idx_n = backbone_indices.get("N")
    idx_ca = backbone_indices.get("CA")
    idx_c = backbone_indices.get("C")

    ca_atom = mol.GetAtomWithIdx(idx_ca)
    idx_cb = None
    for neighbor in ca_atom.GetNeighbors():
        n_idx = neighbor.GetIdx()
        if n_idx not in (idx_n, idx_c) and neighbor.GetAtomicNum() > 1:
            idx_cb = n_idx
            break

    if idx_cb is None:
        return "NoSideChain", 0.0  # gly/achiral

    v_n  = get_vector(conf, idx_ca, idx_n)
    v_c  = get_vector(conf, idx_ca, idx_c)
    v_cb = get_vector(conf, idx_ca, idx_cb)

    volume = float(np.dot(np.cross(v_n, v_c), v_cb))

    if abs(volume) < tol:
        return "Distorted", volume

    same_hand = np.sign(volume) == np.sign(volume_ref)
    label = "L" if same_hand else "D"
    return label, volume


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
    default_params: Chem.rdDistGeom.EmbedParameters = AllChem.ETKDGv3(),
    mapping_ratios: List[Tuple[float, int]] | None = None,
    numConfs: int = 1,
    progress_callback: Callable[[dict[str, Any]], None] | None = None,
) -> bool:
    """
    Iteratively try to embed `rd_mol` using partial coordMaps.
    When `numConfs > 1`, EmbedMultipleConfs is used and success is determined
    by the number of conformers returned.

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
    
    # Get number of fragments in the molecule
    fragments = Chem.GetMolFrags(rd_mol, asMols=False, sanitizeFrags=False)
    n_fragments = len(fragments)

    mapping_ratios = mapping_ratios or [(0.8, 10), (0.6, 10), (0.5, 30)]
    base_params = parameters or default_params

    embedding_start_t = time.monotonic()

    # Total available anchors across all coord maps (union of keys).
    anchors_total_all = len(set().union(*(set(cmap.keys()) for cmap in coord_maps)))

    total_attempts = sum(attempts for _, attempts in mapping_ratios) or 0
    attempt_index = 0

    def _safe_progress(evt: dict[str, Any]) -> None:
        if progress_callback is None:
            return
        try:
            progress_callback(evt)
        except Exception:
            # Never let UI/reporting failures break embedding.
            pass
    
    for mapping_ratio, attempts in mapping_ratios:
        if not (0.0 < mapping_ratio <= 1.0):
            continue

        for attempt in range(attempts):
            attempt_index += 1
            combined_cmap: Dict[int, Point3D] = {}
            for cmap in coord_maps:
                n_select = max(1, int(len(cmap) * mapping_ratio))
                selected_keys = random.sample(list(cmap.keys()), k=min(n_select, len(cmap)))
                for key in selected_keys:
                    combined_cmap[key] = cmap[key]

            anchors_used = len(combined_cmap)
            anchors_total = int(anchors_total_all)
            anchors_kept_pct = (
                (float(anchors_used) / float(anchors_total)) if anchors_total > 0 else None
            )
            mapping_ratio_pct = int(round(float(mapping_ratio) * 100.0))

            params = base_params
            params.SetCoordMap(combined_cmap)
            if not hasattr(params, "trackFailures"):
                params.trackFailures = True
            params.randomSeed = random.randrange(1, 2 ** 31)
            params.embedFragmentsSeparately = not (n_fragments > 1)

            timeout_s = getattr(params, "timeout", None)
            if timeout_s is not None:
                try:
                    timeout_s = float(timeout_s)
                except Exception:
                    timeout_s = None

            _safe_progress(
                {
                    "stage": "embedding",
                    "mode": "coordmap",
                    "state": "starting",
                    "current": int(attempt_index),
                    "total": int(total_attempts),
                    "attempt_index": int(attempt_index),
                    "total_attempts": int(total_attempts),
                    "mapping_ratio": float(mapping_ratio),
                    "mapping_ratio_pct": int(mapping_ratio_pct),
                    "anchors_used": int(anchors_used),
                    "anchors_total": int(anchors_total),
                    "anchors_kept_pct": float(anchors_kept_pct) if anchors_kept_pct is not None else None,
                    "seed": int(params.randomSeed),
                    "timeout_s": timeout_s,
                    "elapsed_s": 0.0,
                    "attempt_elapsed_s": 0.0,
                    "attempt_timeout_s": timeout_s,
                    "embedding_elapsed_total_s": float(time.monotonic() - embedding_start_t),
                }
            )

            stop_evt = threading.Event()
            start_t = time.monotonic()

            def _ticker() -> None:
                if timeout_s is None or timeout_s <= 0:
                    return
                # Keep this relatively low-frequency to avoid excessive DB writes.
                interval_s = 1.0
                while not stop_evt.wait(interval_s):
                    elapsed = time.monotonic() - start_t
                    remaining = max(0.0, timeout_s - elapsed)
                    pct = min(1.0, elapsed / timeout_s) if timeout_s else None
                    _safe_progress(
                        {
                            "stage": "embedding",
                            "mode": "coordmap",
                            "state": "running",
                            "current": int(attempt_index),
                            "total": int(total_attempts),
                            "attempt_index": int(attempt_index),
                            "total_attempts": int(total_attempts),
                            "mapping_ratio": float(mapping_ratio),
                            "mapping_ratio_pct": int(mapping_ratio_pct),
                            "anchors_used": int(anchors_used),
                            "anchors_total": int(anchors_total),
                            "anchors_kept_pct": float(anchors_kept_pct) if anchors_kept_pct is not None else None,
                            "seed": int(params.randomSeed),
                            "timeout_s": timeout_s,
                            "elapsed_s": float(elapsed),
                            "attempt_elapsed_s": float(elapsed),
                            "attempt_timeout_s": timeout_s,
                            "remaining_s": float(remaining),
                            "timeout_ratio": float(pct) if pct is not None else None,
                            "embedding_elapsed_total_s": float(time.monotonic() - embedding_start_t),
                        }
                    )

            ticker_thread = None
            if progress_callback is not None and timeout_s is not None and timeout_s > 0:
                ticker_thread = threading.Thread(target=_ticker, daemon=True)
                ticker_thread.start()

            logger.info(f"Embedding attempt {attempt+1} with mapping ratio {mapping_ratio}...")

            try:
                if numConfs > 1:
                    conf_ids = list(AllChem.EmbedMultipleConfs(rd_mol, numConfs=numConfs, params=params))
                    success = len(conf_ids) >= numConfs
                else:
                    success = AllChem.EmbedMolecule(rd_mol, params) == 0
            finally:
                stop_evt.set()
                if ticker_thread is not None:
                    ticker_thread.join(timeout=0.2)
                elapsed = time.monotonic() - start_t
                _safe_progress(
                    {
                        "stage": "embedding",
                        "mode": "coordmap",
                        "state": "finished",
                        "current": int(attempt_index),
                        "total": int(total_attempts),
                        "attempt_index": int(attempt_index),
                        "total_attempts": int(total_attempts),
                        "mapping_ratio": float(mapping_ratio),
                        "mapping_ratio_pct": int(mapping_ratio_pct),
                        "anchors_used": int(anchors_used),
                        "anchors_total": int(anchors_total),
                        "anchors_kept_pct": float(anchors_kept_pct) if anchors_kept_pct is not None else None,
                        "seed": int(params.randomSeed),
                        "timeout_s": timeout_s,
                        "elapsed_s": float(elapsed),
                        "attempt_elapsed_s": float(elapsed),
                        "attempt_timeout_s": timeout_s,
                        "embedding_elapsed_total_s": float(time.monotonic() - embedding_start_t),
                        "success": bool(success) if "success" in locals() else None,
                    }
                )

            if success:
                return True
            else:
                logger.info(f"Embedding failed (seed={params.randomSeed}; mapping_ratio={mapping_ratio}), retrying...")
    return False

def iterative_embed(
    rd_mol: Chem.Mol,
    coord_maps: dict | List[Dict[int, Point3D]] | None = None,
    *,
    parameters: Chem.rdDistGeom.EmbedParameters | None = None,
    default_params: Chem.rdDistGeom.EmbedParameters = AllChem.ETKDGv3(),
    mapping_ratios: List[Tuple[float, int]] | None = None,
    numConfs: int = 1,
    progress_callback: Callable[[dict[str, Any]], None] | None = None,
) -> bool:
    """
    Try to embed `rd_mol`.

    If `coord_maps` is provided (dict or list of dicts), iteratively try embedding using
    partial coordMaps according to `mapping_ratios`.

    If `coord_maps` is None or empty, embed without coordMap, retrying with random seeds.

    When `numConfs > 1`, EmbedMultipleConfs is used and success is determined by the
    number of conformers returned.
    """
    if rd_mol is None:
        raise ValueError("rd_mol is required")

    def _safe_progress(evt: dict[str, Any]) -> None:
        if progress_callback is None:
            return
        try:
            progress_callback(evt)
        except Exception:
            # Never let UI/reporting failures break embedding.
            pass

    # fragments handling
    fragments = Chem.GetMolFrags(rd_mol, asMols=False, sanitizeFrags=False)
    n_fragments = len(fragments)

    mapping_ratios = mapping_ratios or [(1.0, 10), (0.8, 10), (0.6, 10), (0.5, 30)]
    base_params = parameters or default_params

    embedding_start_t = time.monotonic()

    # Normalize coord_maps into a list (or None)
    if isinstance(coord_maps, dict):
        coord_maps = [coord_maps]
    if coord_maps is not None:
        # treat empty dicts/lists as "no coord map"
        coord_maps = [c for c in coord_maps if c]
        if len(coord_maps) == 0:
            coord_maps = None

    anchors_total_all: int | None = None
    if coord_maps is not None:
        anchors_total_all = len(set().union(*(set(cmap.keys()) for cmap in coord_maps)))

    def _try_embed(params: Chem.rdDistGeom.EmbedParameters) -> bool:
        # embedFragmentsSeparately should be False only when there are multiple fragments
        params.embedFragmentsSeparately = not (n_fragments > 1)

        if numConfs > 1:
            conf_ids = list(AllChem.EmbedMultipleConfs(rd_mol, numConfs=numConfs, params=params))
            return len(conf_ids) >= numConfs
        return AllChem.EmbedMolecule(rd_mol, params) != -1

    params = base_params

    def _run_with_timeout_progress(
        *,
        mode: str,
        payload: dict[str, Any],
        fn: Callable[[], bool],
    ) -> bool:
        timeout_s = getattr(params, "timeout", None)
        if timeout_s is not None:
            try:
                timeout_s = float(timeout_s)
            except Exception:
                timeout_s = None

        # initial event
        _safe_progress(
            {
                "stage": "embedding",
                "mode": mode,
                "state": "starting",
                **payload,
                "timeout_s": timeout_s,
                "elapsed_s": 0.0,
                "attempt_elapsed_s": 0.0,
                "attempt_timeout_s": timeout_s,
                "embedding_elapsed_total_s": float(time.monotonic() - embedding_start_t),
            }
        )

        stop_evt = threading.Event()
        start_t = time.monotonic()

        def _ticker() -> None:
            if timeout_s is None or timeout_s <= 0:
                return
            interval_s = 1.0
            while not stop_evt.wait(interval_s):
                elapsed = time.monotonic() - start_t
                remaining = max(0.0, timeout_s - elapsed)
                pct = min(1.0, elapsed / timeout_s) if timeout_s else None
                _safe_progress(
                    {
                        "stage": "embedding",
                        "mode": mode,
                        "state": "running",
                        **payload,
                        "timeout_s": timeout_s,
                        "elapsed_s": float(elapsed),
                        "attempt_elapsed_s": float(elapsed),
                        "attempt_timeout_s": timeout_s,
                        "remaining_s": float(remaining),
                        "timeout_ratio": float(pct) if pct is not None else None,
                        "embedding_elapsed_total_s": float(time.monotonic() - embedding_start_t),
                    }
                )

        ticker_thread = None
        if progress_callback is not None and timeout_s is not None and timeout_s > 0:
            ticker_thread = threading.Thread(target=_ticker, daemon=True)
            ticker_thread.start()

        try:
            success = fn()
            return success
        finally:
            stop_evt.set()
            if ticker_thread is not None:
                ticker_thread.join(timeout=0.2)
            elapsed = time.monotonic() - start_t
            _safe_progress(
                {
                    "stage": "embedding",
                    "mode": mode,
                    "state": "finished",
                    **payload,
                    "timeout_s": timeout_s,
                    "elapsed_s": float(elapsed),
                    "attempt_elapsed_s": float(elapsed),
                    "attempt_timeout_s": timeout_s,
                    "embedding_elapsed_total_s": float(time.monotonic() - embedding_start_t),
                    "success": bool(success) if "success" in locals() else None,
                }
            )

    # ---- Case A: no coord map provided -> just retry with seeds ----
    if coord_maps is None:
        total_attempts = sum(attempts for _, attempts in mapping_ratios) or 10
        for attempt in range(total_attempts):
            # params = base_params  # deepcopy(base_params)
            params.randomSeed = random.randrange(1, 2**31)

            logger.info(f"Embedding attempt {attempt+1} (no coordMap)...")

            payload = {
                "current": attempt + 1,
                "total": int(total_attempts),
                "attempt_index": attempt + 1,
                "total_attempts": int(total_attempts),
                "seed": int(params.randomSeed),
            }
            if _run_with_timeout_progress(
                mode="no_coordmap",
                payload=payload,
                fn=lambda: _try_embed(params),
            ):
                return True
            logger.info(f"Embedding failed (seed={params.randomSeed}), retrying...")
        return False

    # ---- Case B: coord map(s) provided -> iterative partial coordMap embedding ----
    total_attempts = sum(attempts for _, attempts in mapping_ratios) or 0
    attempt_index = 0
    for mapping_ratio, attempts in mapping_ratios:
        if not (0.0 < mapping_ratio <= 1.0):
            continue

        for attempt in range(attempts):
            attempt_index += 1
            combined_cmap: Dict[int, Point3D] = {}
            for cmap in coord_maps:
                n_select = max(1, int(len(cmap) * mapping_ratio))
                selected_keys = random.sample(list(cmap.keys()), k=min(n_select, len(cmap)))
                for key in selected_keys:
                    combined_cmap[key] = cmap[key]

            anchors_used = len(combined_cmap)
            anchors_total = int(anchors_total_all or 0)
            anchors_kept_pct = (
                (float(anchors_used) / float(anchors_total)) if anchors_total > 0 else None
            )
            mapping_ratio_pct = int(round(float(mapping_ratio) * 100.0))

            # params = base_params  # deepcopy(base_params)
            params.SetCoordMap(combined_cmap)
            params.randomSeed = random.randrange(1, 2**31)

            logger.info(f"Embedding attempt {attempt+1} with mapping ratio {mapping_ratio}...")

            payload = {
                "current": int(attempt_index),
                "total": int(total_attempts),
                "attempt_index": int(attempt_index),
                "total_attempts": int(total_attempts),
                "mapping_ratio": float(mapping_ratio),
                "mapping_ratio_pct": int(mapping_ratio_pct),
                "anchors_used": int(anchors_used),
                "anchors_total": int(anchors_total),
                "anchors_kept_pct": float(anchors_kept_pct) if anchors_kept_pct is not None else None,
                "seed": int(params.randomSeed),
            }
            if _run_with_timeout_progress(
                mode="coordmap",
                payload=payload,
                fn=lambda: _try_embed(params),
            ):
                return True
            logger.info(f"Embedding failed (seed={params.randomSeed}; mapping_ratio={mapping_ratio}), retrying...")

    return False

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

def preset_backbone_dihedrals(mol: Chem.Mol, backbone: Dict, dssp: List[str]):
    try:
        logger.info("Accessing existing conformer...")
        conf = mol.GetConformer()
        logger.info(f"Existing conformer accessed: ID {conf.GetId()}")
    except Exception:
        logger.info("No existing conformer found, generating a new one...")
        # Generate a starting conformation if none exists
        params = AllChem.ETKDGv3()
        params.randomSeed = random.randrange(1, 2**31)
        params.useRandomCoords = True
        AllChem.EmbedMolecule(mol, params)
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

def _get_overlap_match_lengths(l1: List, l2: List) -> int:
    return min(len(l1), len(l2))

def load_templates_from_specs(
    specs: List[TemplateSpec]
) -> List[Template]:
    """Load templates from given specifications.

    `TemplateSpec.pdb_id` can be either:
      - a 4-letter PDB code (e.g. '1crn'), or
      - a path to a local .pdb file (e.g. '/path/to/file.pdb').
    """
    backbone_smarts = Chem.MolFromSmarts("[N:1]-[C:2]-[C:3](=[O:4])")
    templates: List[Template] = []

    for spec in specs:
        pdb_source_path = _resolve_pdb_source(spec.pdb_id)

        mol_template, amap, pdb_block = load_template_fragment_as_rdkit(
            pdb_source=pdb_source_path,
            chain_id=spec.chain_id,
            residues=spec.residues,
            keep_hetatm=False,
            sanitize=True,
            remove_hs=False,
        )
        template = Template(
            rdmol=mol_template,
            amap=amap,
            pdb_block=pdb_block,
            bb_atoms=mol_template.GetSubstructMatches(backbone_smarts),
            conformer=mol_template.GetConformer(),
        )
        # template.bb_dihedrals = [
        #     rdMolTransforms.GetDihedralDeg(template.conformer, *bb_atom)
        #     for bb_atom in template.bb_atoms
        # ]
        templates.append(template)
    return templates

def plot_bounds_matrix(rd_mol, bounds_matrix, title="Distance Bounds Matrix", max_dist_visual=20.0, output_path: Path | None = None):
    """
    Plots the Distance Bounds Matrix with Residue and Chain annotations.
    
    Args:
        rd_mol: The RDKit molecule (must contain PDBResidueInfo).
        bounds_matrix: The NxN numpy array from AllChem.GetMoleculeBoundsMatrix.
        title: Title of the plot.
        max_dist_visual: Cap the colorbar at this distance (in Angstroms) 
                         to prevent 'infinity' or long-range bounds from washing out details.
    """
    
    # 1. Extract Labels and Chain Boundaries
    atom_labels = []
    tick_locs = []
    tick_labels = []
    chain_boundaries = []
    
    last_chain = None
    last_residue_uid = None # Unique ID to track residue changes
    
    for idx, atom in enumerate(rd_mol.GetAtoms()):
        info = atom.GetPDBResidueInfo()
        
        if info:
            chain = info.GetChainId()
            res_name = info.GetResidueName()
            res_num = info.GetResidueNumber()
            atom_name = info.GetName().strip()
            
            # Create a label for hover or detailed inspection
            label = f"{chain}:{res_name}{res_num}.{atom_name}"
            
            # Track residue changes for Axis Ticks
            res_uid = f"{chain}_{res_num}"
            if res_uid != last_residue_uid:
                tick_locs.append(idx)
                # Label format: "A:ALA12"
                tick_labels.append(f"{chain}:{res_name}{res_num}")
                last_residue_uid = res_uid
            
            # Track chain changes for Grid Lines
            if last_chain is not None and chain != last_chain:
                chain_boundaries.append(idx)
            last_chain = chain
            
        else:
            # Fallback if no PDB info
            label = f"Idx:{idx}"
            if idx % 10 == 0: # Arbitrary ticking for non-PDB mols
                tick_locs.append(idx)
                tick_labels.append(str(idx))
        
        atom_labels.append(label)

    # 2. Prepare Data for Plotting
    # We clip the data for visualization because unconstrained bounds might be 1000.0+
    # This ensures the color scale focuses on the relevant constraints (0 to 20A)
    plot_data = np.clip(bounds_matrix, 0, max_dist_visual)

    # 3. Create Plot
    fig, ax = plt.subplots(figsize=(10, 8))
    
    # Plot heatmap
    # cmap='viridis' is good (Dark=0/Low, Yellow=High)
    im = ax.imshow(plot_data, cmap='viridis', origin='upper', interpolation='nearest')
    
    # 4. Configure Axes
    # Only show a subset of ticks to avoid clutter
    # If molecule is huge (>100 residues), sample ticks further
    if len(tick_locs) > 50:
        display_step = len(tick_locs) // 30
        visual_ticks = tick_locs[::display_step]
        visual_labels = tick_labels[::display_step]
    else:
        visual_ticks = tick_locs
        visual_labels = tick_labels

    ax.set_xticks(visual_ticks)
    ax.set_xticklabels(visual_labels, rotation=90, fontsize=8)
    ax.set_yticks(visual_ticks)
    ax.set_yticklabels(visual_labels, fontsize=8)
    
    # 5. Add Grid Lines for Chain Boundaries
    for boundary in chain_boundaries:
        # Horizontal line
        ax.axhline(boundary - 0.5, color='white', linewidth=2, linestyle='--')
        # Vertical line
        ax.axvline(boundary - 0.5, color='white', linewidth=2, linestyle='--')
        # Add text label for the boundary
        ax.text(boundary, 0, "Chain Break", color='white', rotation=90, verticalalignment='bottom')

    # 6. Add Colorbar and Labels
    cbar = plt.colorbar(im)
    cbar.set_label(f'Distance (Å) [Capped at {max_dist_visual}Å]')
    
    ax.set_title(f"{title}\n(Upper Right = Max Bounds | Lower Left = Min Bounds)")
    ax.set_xlabel("Atom Index (Residues)")
    ax.set_ylabel("Atom Index (Residues)")
    
    plt.tight_layout()
    if output_path:
        plt.savefig(output_path)
    else:
        plt.show()

def _resolve_pdb_source(pdb_id_or_path: str) -> Path:
    """
    Resolve a PDB identifier into a local .pdb file path.

    - If `pdb_id_or_path` is an existing .pdb file path -> return it.
    - If it's a 4-letter PDB code -> use cached file in ROOT_PATH/data or
      download from RCSB and cache there, then return the cached path.
    """
    cand = Path(pdb_id_or_path)

    # Case 1: explicit path to a .pdb file
    if cand.suffix.lower() == ".pdb" and cand.exists():
        return cand

    # Case 2: treat as 4-letter PDB ID, cache under ROOT_PATH/data
    code = pdb_id_or_path.strip().lower()
    local_path = Config.SCAFFOLD_FOLDER / f"{code}.pdb"

    if local_path.exists():
        return local_path

    if len(code) == 4 and code.isalnum():
        url = f"https://files.rcsb.org/download/{code}.pdb"
        resp = requests.get(url, timeout=30)
        resp.raise_for_status()
        local_path.write_text(resp.text)
        return local_path

    raise FileNotFoundError(
        f"Cannot resolve PDB source '{pdb_id_or_path}'. "
        "Expected an existing .pdb file path or a 4-letter PDB ID."
    )

def _set_atom_mapping_with_masks(
    backbone_chain: List[Dict[str, int]],
    template: Template,
    match_length: int,
    manual_masks: List[int],
) -> AtomMapping:
    """
    Like _set_atom_mapping, but skips template/backbone positions listed in manual_masks
    (0-based indices into the template/backbone segment).
    """
    cmap: Dict[int, Point3D] = {}
    index_map: List[Tuple[int, int]] = []
    masks = set(manual_masks or [])

    # Ensure we don't go out of bounds
    L = min(match_length, len(backbone_chain), len(template.bb_atoms))

    for j in range(L):        
        if j in masks:
            continue  # skip this residue position entirely        
        bb_atom = backbone_chain[j]
        if not bb_atom:
            continue  # skip if no backbone atoms found for this residue (i.e. non-aa)
        
        tgt_bb_atom = template.bb_atoms[j]

        # N, CA, C, O in order of bb_atom.values()
        for k, atom_idx in enumerate(bb_atom.values()):
            if atom_idx is None:
                continue
            tgt_atom_idx = tgt_bb_atom[k]
            p = template.conformer.GetAtomPosition(int(tgt_atom_idx))
            cmap[int(atom_idx)] = Point3D(p.x, p.y, p.z)
            index_map.append((int(atom_idx), int(tgt_atom_idx)))

    return AtomMapping(position_map=cmap, index_map=index_map)

def set_parameters(*args, **kwargs) -> Chem.rdDistGeom.EmbedParameters:
    """ Set parameters for embedding
    
    Handles:
        - distance geometry method
        - randomSeed
        - useRandomCoords
        - enforceChirality
        - verbose
        - coordMap if exists
        - bounds matrix if exists
    """
    cmap = kwargs.get('cmap', None)
    bounds = kwargs.get('bounds', None)
    
    parameters = kwargs.get('method', AllChem.ETKDGv3())
    parameters.randomSeed = kwargs.get('randomSeed', 0xF00D)
    parameters.useRandomCoords = kwargs.get('useRandomCoords', True)  # True, False
    parameters.enforceChirality = kwargs.get('enforceChirality', False)
    parameters.verbose = kwargs.get('verbose', False)
    parameters.trackFailures = kwargs.get('trackFailures', False)
    parameters.timeout = kwargs.get('timeout', 10)  # seconds
    if cmap:
        parameters.SetCoordMap(cmap)
    if bounds is not None:
        DistanceGeometry.DoTriangleSmoothing(bounds)
        parameters.SetBoundsMat(bounds)
    return parameters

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

def specs_from_scaffold_mappings(
    pdb_id: str,
    scaffold_mappings: List[ScaffoldMapping],
) -> List[TemplateSpec]:
    """
    Convert scaffold mappings into TemplateSpec entries (one per enabled chain).
    """
    specs: List[TemplateSpec] = []
    for sm in scaffold_mappings:
        if not sm.enabled:
            continue

        # residues as "start-end", e.g. "1-9"
        residues_str = f"{sm.start}-{sm.end}"
        spec = TemplateSpec(
            pdb_id=pdb_id,
            chain_id=sm.chain_id,
            residues=residues_str,
            offset=sm.offset,
        )
        specs.append(spec)
    return specs

def translate_fragment_inplace(mol, frag_idx, translation):
    conf = mol.GetConformer()
    for atom_idx in frag_idx:
        pos = conf.GetAtomPosition(atom_idx)
        conf.SetAtomPosition(
            atom_idx,
            Point3D(
                pos.x + translation[0], pos.y + translation[1], pos.z + translation[2]
            ),
        )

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

def update_bounds_matrix_from_templates(rd_mol, atom_mappings_by_chain, templates_by_chain):
    """
    Updates the distance bounds matrix of rd_mol to enforce template geometries
    for mapped regions (1-2 up to 1-5 interactions).
    """
    n_atoms = rd_mol.GetNumAtoms()
    
    # 1. Initialize the bounds matrix from topological distance data
    #    This calculates the default bounds based on connectivity (1-2, 1-3, etc.)
    bounds_mat = AllChem.GetMoleculeBoundsMatrix(rd_mol)
    
    # 2. Iterate through mapped chains
    for chain_idx, atom_mapping in atom_mappings_by_chain.items():
        template = templates_by_chain[chain_idx]
        template_conf = template.rdmol.GetConformer()
        
        # Get the sorted list of mapped atom indices (query indices)
        # We need them sorted to easily check for 1-2, 1-3 relationships in sequence
        # Assuming mapped atoms are sequential backbone atoms here.
        # If your mapping is not sequential, you need to be careful with the loop below.
        mapped_query_indices = sorted(list(atom_mapping.position_map.keys()))
        
        # We also need a way to map query_idx back to template_idx to get coordinates
        # atom_mapping.index_map is usually [(query_idx, template_idx), ...]
        query_to_temp = dict(atom_mapping.index_map)

        # 3. Apply constraints for 1-k relationships (local geometry)
        max_neighbor_distance = 5 # 1-2, 1-3, 1-4, 1-5
        
        for i in range(len(mapped_query_indices)):
            q_idx_i = mapped_query_indices[i]
            
            # Look ahead up to 5 atoms in the mapped sequence
            for j in range(1, max_neighbor_distance + 1):
                if i + j >= len(mapped_query_indices):
                    break
                    
                q_idx_j = mapped_query_indices[i+j]
                
                # Verify these two atoms are actually mapped to the template
                if q_idx_i in query_to_temp and q_idx_j in query_to_temp:
                    t_idx_i = query_to_temp[q_idx_i]
                    t_idx_j = query_to_temp[q_idx_j]
                    
                    # Get positions from template
                    pos_i = template_conf.GetAtomPosition(t_idx_i)
                    pos_j = template_conf.GetAtomPosition(t_idx_j)
                    
                    # Calculate template distance
                    dist = (pos_i - pos_j).Length()
                    
                    # Update the bounds matrix
                    # bounds_mat[i, j] is the UPPER bound (max distance)
                    # bounds_mat[j, i] is the LOWER bound (min distance)
                    
                    # We allow a small tolerance (slack) so we don't make it impossible
                    slack = [0.2, 0.5]  # Angstroms
                    
                    # Set Lower Bound (j, i)
                    if dist - slack[0] > bounds_mat[q_idx_j, q_idx_i]:
                        bounds_mat[q_idx_j, q_idx_i] = dist - slack[0]
                        
                    # Set Upper Bound (i, j)
                    if dist + slack[1] < bounds_mat[q_idx_i, q_idx_j]:
                        bounds_mat[q_idx_i, q_idx_j] = dist + slack[1]
    return bounds_mat

def update_parameters(
    override_params: dict,
) -> dict:    
    EMBED_METHOD = {
        'ETDG': AllChem.ETDG,
        'ETDGv2': AllChem.ETDGv2,
        'ETKDG': AllChem.ETKDG,
        'ETKDGv2': AllChem.ETKDGv2,
        'ETKDGv3': AllChem.ETKDGv3,
        'KDG': AllChem.KDG,
        'srETKDGv3': AllChem.srETKDGv3,
    }

    default_embed_params = {
        "custom_bounds": None,
        "enforce_chirality": False,
        "ignore_smoothing_failures": True,
        "method": EMBED_METHOD["ETKDGv3"],
        "num_threads": 4,
        "timeout": 50,
        "track_failures": False,
        "use_basic_knowledge": False,
        "use_random_coords": True,
    }
    # Merge defaults + overrides without mutating caller input
    embed_params = {**default_embed_params, **(override_params or {})}
    return embed_params

def write_pdb(mol, filename):
    pdb_string = Chem.MolToPDBBlock(mol)
    with open(filename, "w") as f:
        f.write(pdb_string)
        
        

def embed_from_scaffold_mappings(
    biln: str,
    pdb_id: str,
    scaffold_mappings: List[ScaffoldMapping],
    output_path: Path,
    *,
    mapping_ratios: List[Tuple[float, int]] = [(1.0, 5), (0.8, 10), (0.6, 10), (0.5, 30)],
    num_confs: int = 1,
    add_hs: bool = False,
    default_params: Chem.rdDistGeom.EmbedParameters = AllChem.ETKDGv3(),
    use_random_coords: bool = False,
    enforce_chirality: bool = False,
    ignore_smoothing_failures: bool = True,
    use_basic_knowledge: bool = True,
    timeout: int = 10,
    num_threads: int = 4,
    use_custom_bounds: bool = False,
) -> Chem.Mol:
    """
    Generate a conformer using per-chain scaffold mappings and a single template PDB id.
    """
    output_path = Path(output_path)
    output_path.mkdir(parents=True, exist_ok=True)

    # 1. Build pyPept molecule
    rd_mol, pp_mol, pp_seq = get_molecule(biln)
    write_pdb(rd_mol, output_path / "prefit_initial.pdb")

    n_chains = pp_seq.s_chains['s_nChains']

    # 2. Convert scaffold mappings -> TemplateSpec
    specs = specs_from_scaffold_mappings(pdb_id=pdb_id, scaffold_mappings=scaffold_mappings)

    # 3. Load templates
    templates = load_templates_from_specs(specs)
    for i, tmpl in enumerate(templates):
        write_pdb(tmpl.rdmol, output_path / f"prefit_template_chain_{i}.pdb")

    # 4. Map enabled mappings to chains (simple case: order == chain index)
    enabled = [sm for sm in scaffold_mappings if sm.enabled]
    if len(enabled) != len(templates):
        raise ValueError("Enabled scaffold count does not match loaded templates count.")

    if len(enabled) > n_chains:
        raise ValueError("More enabled scaffold mappings than BILN chains.")

    # For now assume chain indices 0..len(enabled)-1
    templates_by_chain: Dict[int, Template] = {}
    masks_by_chain: Dict[int, List[int]] = {}
    template_offsets: List[int] = [0] * n_chains

    for chain_idx, (sm, tmpl) in enumerate(zip(enabled, templates)):
        templates_by_chain[chain_idx] = tmpl
        masks_by_chain[chain_idx] = sm.manual_masks or []
        template_offsets[chain_idx] = sm.offset

    # 5. Backbones per chain, apply offsets
    backbone_by_chain = get_backbones(molecule=pp_mol, template_offsets=template_offsets)

    # 6. Overlap match lengths
    overlap_match_lengths: Dict[int, int] = {}
    for chain_idx, tmpl in templates_by_chain.items():
        bb_chain = backbone_by_chain.get(chain_idx, [])
        match_len = _get_overlap_match_lengths(bb_chain, tmpl.bb_atoms)
        overlap_match_lengths[chain_idx] = match_len

    # 7. Atom mappings with masks
    atom_mappings_by_chain: Dict[int, AtomMapping] = {}
    for chain_idx, bb_chain in backbone_by_chain.items():
        tmpl = templates_by_chain.get(chain_idx)
        if tmpl is None:
            continue
        match_length = overlap_match_lengths[chain_idx]
        masks = masks_by_chain.get(chain_idx, [])
        atom_mapping = _set_atom_mapping_with_masks(
            backbone_chain=bb_chain,
            template=tmpl,
            match_length=match_length,
            manual_masks=masks,
        )
        atom_mappings_by_chain[chain_idx] = atom_mapping

    # 8. Optional: custom bounds
    custom_bounds = None
    if use_custom_bounds and atom_mappings_by_chain:
        custom_bounds = update_bounds_matrix_from_templates(rd_mol, atom_mappings_by_chain, templates_by_chain)
        plot_bounds_matrix(
            rd_mol,
            custom_bounds,
            title="Constraint Matrix: Template",
            output_path=output_path / "bounds_matrix.png",
        )

    # 9. Embedding parameters
    parameters = set_parameters(
        method=default_params,
        useRandomCoords=use_random_coords,
        trackFailures=True,
        enforceChirality=enforce_chirality,
        ignoreSmoothingFailures=ignore_smoothing_failures,
        useBasicKnowledge=use_basic_knowledge,
        timeout=timeout,
        numThreads=num_threads,
        bounds=custom_bounds,
    )

    # 10. coord_maps list to drive iterative embedding
    coord_maps = [m.position_map for m in atom_mappings_by_chain.values()]

    if add_hs:
        rd_mol = Chem.AddHs(rd_mol)

    success = embed_with_iterative_coordmap(
        rd_mol,
        coord_maps,
        parameters=parameters,
        mapping_ratios=mapping_ratios,
        numConfs=num_confs,
    )

    if not success:
        print("All embedding attempts from scaffold mappings failed.")
        return rd_mol

    print("Embedding from scaffold mappings succeeded.")

    # Optional alignment if not using random coords
    if not parameters.useRandomCoords and templates_by_chain:
        first_chain = sorted(templates_by_chain.keys())[0]
        index_map = atom_mappings_by_chain[first_chain].index_map
        tmpl = templates_by_chain[first_chain]
        for conf_id in range(rd_mol.GetNumConformers()):
            rms = AllChem.AlignMol(
                rd_mol,
                tmpl.rdmol,
                atomMap=index_map,
                prbCid=conf_id,
                refCid=0,
            )
            print(f"RMSD after alignment (confId={conf_id}): {rms:.3f} Å")

    write_pdb(rd_mol, output_path / "prefit_final_embedded.pdb")
    return rd_mol




scaffolds = [
    ScaffoldMapping(
        enabled=True,
        chain_id="A",
        start=1,
        end=9,
        offset=2,
        manual_masks=[1],  # skip second residue in segment
    ),
    ScaffoldMapping(
        enabled=False,
        chain_id="A",
        start=1,
        end=2,
        offset=0,
        manual_masks=[],
    ),
]

biln = "P-A-A-A-G-A-C(1,3)-D-R-G-E-T-A.S-N-F-N-V-C(1,3)-R-L-P-G-A-F-H-N-I-L-A"
pdb_id = "1crn"
output_path = ROOT_PATH / "data"

scaffold_mappings = scaffolds
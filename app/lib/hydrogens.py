"""Hydrogen preparation shared by the 3D paths (protonation, explicit H, PDB names of the H)."""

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

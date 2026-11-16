"""Post-embedding checks (plan §4.8). Stereo check used by the global restrained mode (PR 6) and,
later, by the local rebuild validation."""

from __future__ import annotations

from typing import Any, Dict, List

from rdkit import Chem


def _cip_labels(mol: Chem.Mol) -> Dict[int, str]:
    return dict(Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False))


def graph_stereo(mol: Chem.Mol) -> Dict[int, str]:
    """R/S labels defined by the molecular graph (chiral tags), ignoring any conformer."""
    graph = Chem.Mol(mol)
    graph.RemoveAllConformers()
    return {idx: lab for idx, lab in _cip_labels(graph).items() if lab in ("R", "S")}


def stereo_mismatches(mol: Chem.Mol, reference: Dict[int, str], conf_id: int = -1) -> List[Dict[str, Any]]:
    """Stereocentres whose handedness in conformer ``conf_id`` differs from ``reference`` (graph labels)."""
    if not reference:
        return []
    from3d = Chem.Mol(mol, confId=conf_id) if conf_id >= 0 else Chem.Mol(mol)
    Chem.AssignStereochemistryFrom3D(from3d, confId=-1)
    labels = _cip_labels(from3d)
    out = []
    for idx, expected in reference.items():
        found = labels.get(idx)
        if found != expected:
            info = mol.GetAtomWithIdx(idx).GetPDBResidueInfo()
            residue = f"{info.GetResidueName().strip()}{info.GetResidueNumber()}" if info else None
            out.append({"atom": idx, "residue": residue, "expected": expected, "found": found})
    return out

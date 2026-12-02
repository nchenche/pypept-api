"""How closely a conformer sits on its template, per residue (template-viewer, plan §2.3).

The atom pairs are the ones the template job matched: ``ResidueUnit.template_coords`` (designed
heavy-atom index -> template xyz, matched by molecular graph). Distances are measured in the
delivered frame, without re-alignment (decision Q7).

- Backbone: the matched atoms among ``unit.backbone`` (N, CA, C, O).
- Side chain: the other matched heavy atoms, only when the user did not edit the residue
  (decision Q6: an edited residue has no meaningful side-chain partner).

Pure chemistry: no Flask or Mongo.
"""

from __future__ import annotations

from typing import Any, Dict, Iterable, List, Optional

import numpy as np
from rdkit import Chem

from app.lib.embedding.rebuild_plan import RebuildPlan, ResidueAction, ResidueUnit
from app.lib.embedding.template_model import normalize_resname

# Reasons that mean the user changed the residue (plan finding #12); the others (missing_atoms,
# partial_backbone, ...) mean the template is incomplete.
EDIT_REASONS = frozenset({
    "sidechain_changed", "backbone_type_change", "chirality_change", "n_methylation_change",
    "proline_change", "stereo_changed", "geometry_changed", "not_amino_acid",
})

# Colour bins on the residue deviation (decision Q5), in Å.
GOOD_MAX = 0.5
FAIR_MAX = 1.5


def fit_bin(deviation: Optional[float]) -> Optional[str]:
    """``good`` < 0.5 Å, ``fair`` < 1.5 Å, ``poor`` otherwise; ``None`` without a measure."""
    if deviation is None:
        return None
    if deviation < GOOD_MAX:
        return "good"
    if deviation < FAIR_MAX:
        return "fair"
    return "poor"


def _stats(distances: List[float]) -> Optional[Dict[str, Any]]:
    if not distances:
        return None
    d = np.asarray(distances, dtype=float)
    return {"n": int(d.size), "rmsd": round(float(np.sqrt((d ** 2).mean())), 3), "max": round(float(d.max()), 3)}


def _distances(pos: np.ndarray, coords: Dict[int, Any]) -> Dict[int, float]:
    return {
        int(i): float(np.linalg.norm(pos[int(i)] - np.asarray(xyz, dtype=float)))
        for i, xyz in coords.items()
    }


def is_edited(unit: ResidueUnit) -> bool:
    """The user changed this residue: it is not kept and either a reason says so, or its residue type
    differs from the template's. The name test catches a design that is a superset of the template
    residue (Ala -> Phe is classified ``missing_atoms``, like an incomplete template residue)."""
    if unit.action == ResidueAction.KEEP:
        return False
    if any(r in EDIT_REASONS for r in unit.reasons):
        return True
    if unit.template is None or not unit.resname:
        return False
    return normalize_resname(unit.resname) != normalize_resname(unit.template.resname)


def _atom_name(mol: Chem.Mol, unit: ResidueUnit, idx: int) -> str:
    if idx in unit.atom_names:
        return unit.atom_names[idx]
    info = mol.GetAtomWithIdx(idx).GetPDBResidueInfo()
    return info.GetName().strip() if info is not None else f"{mol.GetAtomWithIdx(idx).GetSymbol()}{idx}"


def _pdb_residue(mol: Chem.Mol, unit: ResidueUnit) -> Optional[Dict[str, Any]]:
    """Chain id / residue number / name of the residue in the delivered PDB (viewer addressing)."""
    for idx in [unit.backbone.get("CA"), *unit.atom_indices]:
        if idx is None:
            continue
        info = mol.GetAtomWithIdx(int(idx)).GetPDBResidueInfo()
        if info is not None:
            return {
                "chain": info.GetChainId().strip(), "resnum": int(info.GetResidueNumber()),
                "icode": info.GetInsertionCode().strip(), "resname": info.GetResidueName().strip(),
            }
    return None


def _residue_fit(mol: Chem.Mol, pos: np.ndarray, unit: ResidueUnit, *, rebuilt: bool) -> Dict[str, Any]:
    edited = is_edited(unit)
    out: Dict[str, Any] = {
        "chain": unit.chain, "index": unit.index, "global_index": unit.global_index, "label": unit.label,
        "pdb": _pdb_residue(mol, unit),
        "template": unit.template.label if unit.template is not None else None,
        "action": unit.action.value, "reasons": list(unit.reasons), "edited": edited, "rebuilt": rebuilt,
        "backbone": None, "side_chain": None, "worst_atom": None, "deviation": None, "bin": None,
    }
    if unit.action == ResidueAction.UNMAPPED or not unit.template_coords:
        return out
    dist = _distances(pos, unit.template_coords)
    bb_atoms = {int(i) for i in unit.backbone.values() if i is not None}
    bb = {i: d for i, d in dist.items() if i in bb_atoms}
    sc = {} if edited else {i: d for i, d in dist.items() if i not in bb_atoms}
    counted = {**bb, **sc}
    out["backbone"] = _stats(list(bb.values()))
    out["side_chain"] = _stats(list(sc.values()))
    if counted:
        worst = max(counted, key=counted.get)
        out["worst_atom"] = {"name": _atom_name(mol, unit, worst), "distance": round(counted[worst], 3)}
    rmsds = [s["rmsd"] for s in (out["backbone"], out["side_chain"]) if s is not None]
    out["deviation"] = max(rmsds) if rmsds else None
    out["bin"] = fit_bin(out["deviation"])
    out["_bb"] = list(bb.values())
    out["_sc"] = list(sc.values())
    return out


def _flatten(residues: Iterable[Dict[str, Any]], key: str) -> List[float]:
    return [d for r in residues for d in r.get(key, [])]


def template_fit(mol: Chem.Mol, plan: RebuildPlan, *, pipeline_mode: str, conf_id: int = -1) -> Dict[str, Any]:
    """Per-residue and global fit of conformer ``conf_id`` of ``mol`` on the template.

    ``mol`` is the delivered molecule (template frame) whose heavy atoms keep the indices of the
    plan's designed molecule (hydrogens come after them). ``rebuilt`` marks the residues of the
    mode-A fragments, only when the conformer came from mode A (``pipeline_mode='local_rebuild'``).
    ``kept`` covers the atoms mode A keeps (``ResidueUnit.fixed_coords``), the set of
    ``validation.template_rmsd``.
    """
    pos = mol.GetConformer(conf_id).GetPositions()
    rebuilt_set = (
        {int(g) for f in plan.fragments for g in f.residue_indices}
        if pipeline_mode == "local_rebuild" else set()
    )
    residues = [_residue_fit(mol, pos, u, rebuilt=u.global_index in rebuilt_set) for u in plan.units]
    focus = [r for r in residues if r["edited"] or r["rebuilt"]]
    counts: Dict[str, int] = {}
    for u in plan.units:
        counts[u.action.value] = counts.get(u.action.value, 0) + 1
    kept: List[float] = []
    for u in plan.units:
        kept.extend(_distances(pos, u.fixed_coords()).values())

    out = {
        "pipeline_mode": pipeline_mode,
        "conf_id": int(conf_id),
        "n_residues": len(residues),
        "counts": counts,
        "thresholds": {"good": GOOD_MAX, "fair": FAIR_MAX},
        "backbone": _stats(_flatten(residues, "_bb")),
        "side_chain": _stats(_flatten(residues, "_sc")),
        "kept": _stats(kept),
        "focus": {
            "n_residues": len(focus),
            "backbone": _stats(_flatten(focus, "_bb")),
            "side_chain": _stats(_flatten(focus, "_sc")),
        },
    }
    for r in residues:
        r.pop("_bb", None)
        r.pop("_sc", None)
    out["residues"] = residues
    return out


def template_fit_log_entry(fit: Dict[str, Any], *, max_residues: int = 10) -> Dict[str, Any]:
    """Compact embed-log entry: the global numbers and the worst residues (the full per-residue
    list is in ``result_ref.template_fit``)."""
    measured = [r for r in fit["residues"] if r["deviation"] is not None]
    worst = sorted(measured, key=lambda r: r["deviation"], reverse=True)[:max_residues]
    return {
        "type": "template_fit",
        **{k: fit[k] for k in ("pipeline_mode", "conf_id", "n_residues", "counts", "thresholds",
                               "backbone", "side_chain", "kept", "focus")},
        "bins": {b: sum(1 for r in measured if r["bin"] == b) for b in ("good", "fair", "poor")},
        "worst_residues": [
            {k: r[k] for k in ("label", "template", "action", "edited", "rebuilt", "deviation", "bin", "worst_atom")}
            for r in worst
        ],
    }

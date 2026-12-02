"""Post-embedding checks (plan §4.8). The stereo helpers are used by the global restrained mode
(PR 6) and the grafting score (PR 8); the ``check_*`` functions validate the local rebuild
result after minimisation (PR 9).

A :class:`CheckResult` is ``passed`` when nothing was found; otherwise its ``severity`` is the
worst finding (``warning`` or ``error``). ``atoms`` lists the atoms behind the error-level
findings, so the caller can tell which rebuilt fragment caused them (not serialised).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Literal, Mapping, Optional, Sequence, Tuple

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

Severity = Literal["info", "warning", "error"]
MIN_BOND_SEPARATION = 4            # clash pairs must be more than three bonds apart
MAX_REPORTED = 10
CIS_TRANS_BOUNDARY_DEG = 90.0      # |ω| below: cis, above: trans


@dataclass
class CheckResult:
    name: str
    passed: bool
    severity: Severity
    details: Dict[str, Any] = field(default_factory=dict)
    atoms: List[int] = field(default_factory=list)

    @property
    def is_error(self) -> bool:
        return self.severity == "error"

    def to_dict(self) -> Dict[str, Any]:
        return {"name": self.name, "passed": self.passed, "severity": self.severity, "details": self.details}


def _result(name: str, errors: bool, warnings: bool, details: Dict[str, Any],
            atoms: Iterable[int] = ()) -> CheckResult:
    severity: Severity = "error" if errors else "warning" if warnings else "info"
    return CheckResult(name, not (errors or warnings), severity, details, sorted(set(atoms)) if errors else [])


def residue_label(mol: Chem.Mol, idx: int) -> Optional[str]:
    info = mol.GetAtomWithIdx(int(idx)).GetPDBResidueInfo()
    return f"{info.GetResidueName().strip()}{info.GetResidueNumber()}" if info else None


def atom_label(mol: Chem.Mol, idx: int) -> str:
    info = mol.GetAtomWithIdx(int(idx)).GetPDBResidueInfo()
    if info is None:
        return f"{mol.GetAtomWithIdx(int(idx)).GetSymbol()}{idx}"
    return f"{info.GetResidueName().strip()}{info.GetResidueNumber()}:{info.GetName().strip()}"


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
            out.append({"atom": idx, "residue": residue_label(mol, idx), "expected": expected, "found": found})
    return out


def _bond_cip(mol: Chem.Mol) -> Dict[Tuple[int, int], str]:
    rdCIPLabeler.AssignCIPLabels(mol)
    return {
        (b.GetBeginAtomIdx(), b.GetEndAtomIdx()): b.GetProp("_CIPCode")
        for b in mol.GetBonds()
        if b.GetBondType() == Chem.BondType.DOUBLE and b.HasProp("_CIPCode")
    }


def graph_bond_stereo(mol: Chem.Mol) -> Dict[Tuple[int, int], str]:
    """E/Z labels of the stereo double bonds defined by the molecular graph."""
    graph = Chem.Mol(mol)
    graph.RemoveAllConformers()
    return {k: v for k, v in _bond_cip(graph).items() if v in ("E", "Z")}


def bond_stereo_mismatches(mol: Chem.Mol, reference: Dict[Tuple[int, int], str],
                           conf_id: int = -1) -> List[Dict[str, Any]]:
    if not reference:
        return []
    from3d = Chem.Mol(mol, confId=conf_id) if conf_id >= 0 else Chem.Mol(mol)
    Chem.AssignStereochemistryFrom3D(from3d, confId=-1)
    labels = _bond_cip(from3d)
    return [
        {"atoms": list(pair), "residue": residue_label(mol, pair[0]), "expected": expected,
         "found": labels.get(pair)}
        for pair, expected in reference.items() if labels.get(pair) != expected
    ]


# ---------------------------------------------------------------------------
# Checks (plan §4.8)
# ---------------------------------------------------------------------------

def check_stereo(reference: Chem.Mol, mol3d: Chem.Mol, *, conf_id: int = -1) -> CheckResult:
    """Stereocentres and stereo double bonds of the graph of ``reference`` vs the 3D structure
    ``mol3d`` (same atom indices). Any mismatch is an error."""
    centres = stereo_mismatches(mol3d, graph_stereo(reference), conf_id)
    bonds = bond_stereo_mismatches(mol3d, graph_bond_stereo(reference), conf_id)
    atoms = [m["atom"] for m in centres] + [a for m in bonds for a in m["atoms"]]
    details = {"centres": centres, "double_bonds": bonds}
    return _result("stereo", bool(centres or bonds), False, details, atoms)


def dihedral_deg(p0, p1, p2, p3) -> float:
    p0, p1, p2, p3 = (np.asarray(p, dtype=float) for p in (p0, p1, p2, p3))
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))


def _angle_diff(a: float, b: float) -> float:
    return abs((a - b + 180.0) % 360.0 - 180.0)


def _is_cis(omega: float) -> bool:
    return abs(omega) < CIS_TRANS_BOUNDARY_DEG


def check_omegas(
    mol3d: Chem.Mol,
    peptide_bonds: Sequence[Mapping[str, Any]],
    template_omegas: Mapping[Tuple[int, int, int, int], float],
    tol_deg: float,
    *,
    conf_id: int = -1,
) -> CheckResult:
    """ω of each peptide bond ``{"atoms": (CA, C, N, CA'), "residue": label, "tertiary_n": bool}``.

    With a template ω (keyed by the atom quadruple): error when the cis/trans class changes or
    ω moves by more than ``tol_deg``. Without: trans is expected (within ``tol_deg`` of 180°);
    a cis or non-planar bond is an error, a warning on a tertiary amide (X-Pro, N-methyl; Q28).
    """
    pos = mol3d.GetConformer(conf_id).GetPositions()
    errors, warnings, atoms = [], [], []
    measured = 0
    for bond in peptide_bonds:
        quad = tuple(int(a) for a in bond["atoms"])
        omega = dihedral_deg(*(pos[a] for a in quad))
        measured += 1
        ref = template_omegas.get(quad)
        item = {"residue": bond.get("residue"), "atoms": list(quad), "omega_deg": round(omega, 1),
                "template_deg": None if ref is None else round(ref, 1)}
        if ref is not None:
            if _is_cis(omega) != _is_cis(ref) or _angle_diff(omega, ref) > tol_deg:
                errors.append({**item, "issue": "differs_from_template"})
                atoms.extend(quad)
        elif _is_cis(omega):
            if bond.get("tertiary_n"):
                warnings.append({**item, "issue": "cis_tertiary_amide"})
            else:
                errors.append({**item, "issue": "cis_without_template"})
                atoms.extend(quad)
        elif _angle_diff(omega, 180.0) > tol_deg:
            if bond.get("tertiary_n"):
                # Decision Q28: an N-methylated residue on a backbone built for an NH residue
                # (e.g. in a helix) strains this bond; the structure is kept with a warning.
                warnings.append({**item, "issue": "non_planar_tertiary_amide"})
            else:
                errors.append({**item, "issue": "non_planar"})
                atoms.extend(quad)
    details = {"measured": measured, "tolerance_deg": tol_deg,
               "errors": errors[:MAX_REPORTED], "warnings": warnings[:MAX_REPORTED],
               "n_errors": len(errors), "n_warnings": len(warnings)}
    return _result("omega", bool(errors), bool(warnings), details, atoms)


def check_clashes(mol3d: Chem.Mol, *, factor: float, severe_factor: float, conf_id: int = -1) -> CheckResult:
    """Heavy-atom pairs more than three bonds apart closer than ``severe_factor·(r_i+r_j)`` (error)
    or ``factor·(r_i+r_j)`` (warning); reports the counts and the worst pairs (lowest d/(r_i+r_j))."""
    heavy = [a.GetIdx() for a in mol3d.GetAtoms() if a.GetAtomicNum() > 1]
    table = Chem.GetPeriodicTable()
    radii = np.array([table.GetRvdw(mol3d.GetAtomWithIdx(i).GetAtomicNum()) for i in heavy])
    pos = mol3d.GetConformer(conf_id).GetPositions()[heavy]
    topo = Chem.GetDistanceMatrix(mol3d)[np.ix_(heavy, heavy)]
    d = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=-1)
    ratio = d / (radii[:, None] + radii[None, :])
    upper = np.triu(np.ones_like(d, dtype=bool), k=1) & (topo >= MIN_BOND_SEPARATION)
    severe = upper & (ratio < severe_factor)
    mild = upper & (ratio < factor) & ~severe
    pairs = [
        (float(ratio[i, j]), heavy[i], heavy[j], float(d[i, j]), "error" if severe[i, j] else "warning")
        for i, j in zip(*np.nonzero(severe | mild))
    ]
    pairs.sort()
    worst = [
        {"atoms": [a, b], "labels": [atom_label(mol3d, a), atom_label(mol3d, b)],
         "distance": round(dist, 3), "ratio": round(r, 3), "severity": sev}
        for r, a, b, dist, sev in pairs[:MAX_REPORTED]
    ]
    atoms = [a for _r, x, y, _d, sev in pairs if sev == "error" for a in (x, y)]
    details = {"factor": factor, "severe_factor": severe_factor, "n_severe": int(severe.sum()),
               "n_clashes": int(mild.sum()), "worst": worst,
               "min_ratio": round(float(ratio[upper].min()), 3) if upper.any() else None}
    return _result("clashes", bool(severe.any()), bool(mild.any()), details, atoms)


def _xyz(p: Any) -> List[float]:
    return [float(p.x), float(p.y), float(p.z)] if hasattr(p, "x") else [float(c) for c in p]


def check_template_rmsd(mol3d: Chem.Mol, kept_atoms: Mapping[int, Any], *, tolerance: float,
                        conf_id: int = -1) -> CheckResult:
    """RMSD and maximum displacement of the restrained template atoms after minimisation; a
    warning when the maximum exceeds twice the restraint tolerance."""
    if not kept_atoms:
        return _result("template_rmsd", False, False, {"n_atoms": 0, "rmsd": None, "max_displacement": None})
    pos = mol3d.GetConformer(conf_id).GetPositions()
    idx = sorted(int(i) for i in kept_atoms)
    ref = np.array([_xyz(kept_atoms[i]) for i in idx])
    dev = np.linalg.norm(pos[idx] - ref, axis=1)
    worst = int(np.argmax(dev))
    details = {
        "n_atoms": len(idx), "rmsd": round(float(np.sqrt((dev ** 2).mean())), 4),
        "max_displacement": round(float(dev[worst]), 4), "worst_atom": atom_label(mol3d, idx[worst]),
        "tolerance": tolerance, "limit": round(2 * tolerance, 4),
    }
    return _result("template_rmsd", False, bool(dev[worst] > 2 * tolerance), details)

"""Force-field set-up, restrained minimisation and context energies (plan §4.6, §4.7; PR 9).

MMFF94 / MMFF94s are preferred; UFF is the fallback when MMFF lacks parameters for the molecule
(boron, selenium…); without either the minimisation is skipped and reported. Electrostatics use
a distance-dependent dielectric (ε = 4r): a peptide minimised in vacuum with a constant
dielectric collapses its charged side chains onto each other. MMFF non-bonded pairs further than
9 Å apart at the start are left out (the pair list is static; restrained moves are small).

Built from the prototype helpers ``set_force_field`` / ``minimize_with_ff`` of the local (untracked)
``app/lib/conformer_test.py``, which is not imported.
"""

from __future__ import annotations

import time
from dataclasses import asdict, dataclass
from typing import Any, Dict, Iterable, Mapping, Optional, Sequence, Tuple

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

from app.lib.embedding.options import MinimizationOptions

MMFF_VARIANTS = ("MMFF94", "MMFF94s")
DIELECTRIC_MODEL_DISTANCE = 2      # RDKit: 1 constant, 2 distance-dependent
DIELECTRIC_CONSTANT = 4.0
NONBONDED_THRESH = 9.0             # Å; MMFF non-bonded pair list cutoff (RDKit default 100: every pair)
MINIMIZE_CHUNK = 50                # iterations per Minimize() call (to count iterations and detect a plateau)
ENERGY_PLATEAU = 0.5               # kcal/mol; a chunk that lowers the energy less than this ends the run
START_TOLERANCE = 1e-3             # Å; a restrained atom further from its target is moved there first

XYZLike = Any   # Point3D or a 3-sequence


@dataclass
class MinimizationResult:
    force_field: Optional[str]
    converged: bool
    n_iter: int
    energy_before: Optional[float]
    energy_after: Optional[float]
    restrained_atoms: int
    fallback_reason: Optional[str] = None
    skipped: bool = False
    stop: Optional[str] = None            # converged | energy_plateau | max_iterations
    elapsed_s: float = 0.0

    def to_dict(self) -> Dict[str, Any]:
        out = asdict(self)
        for key in ("energy_before", "energy_after"):
            if out[key] is not None:
                out[key] = round(out[key], 3)
        out["elapsed_s"] = round(self.elapsed_s, 3)
        return out

    def to_entry(self) -> Dict[str, Any]:
        return {"type": "minimization", **self.to_dict()}


def mmff_properties(mol: Chem.Mol, variant: str = "MMFF94"):
    """MMFF typing of ``mol`` (``None`` when a parameter is missing), with the ε = 4r dielectric."""
    if variant not in MMFF_VARIANTS:
        raise ValueError(f"unknown MMFF variant {variant!r}")
    if not AllChem.MMFFHasAllMoleculeParams(mol):
        return None
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant=variant, mmffVerbosity=0)
    if props is None:
        return None
    props.SetMMFFDielectricModel(DIELECTRIC_MODEL_DISTANCE)
    props.SetMMFFDielectricConstant(DIELECTRIC_CONSTANT)
    return props


def set_force_field(
    mol: Chem.Mol,
    force_field: str = "MMFF94",
    *,
    conf_id: int = -1,
    mmff_props: Any = None,
) -> Tuple[Any, Optional[str], Optional[str]]:
    """``(force field, name, fallback_reason)`` for conformer ``conf_id`` of ``mol``.

    ``force_field`` is ``MMFF94``, ``MMFF94s`` or ``UFF``. An MMFF request falls back to UFF
    when MMFF lacks parameters (``fallback_reason="mmff_params_missing"``); the force field is
    ``None`` when UFF lacks them too. Non-bonded terms between disconnected pieces are kept
    (``ignoreInterfragInteractions=False``): context molecules are cut into pieces.
    ``mmff_props`` reuses the typing of a molecule with the same topology.
    """
    reason = None
    if force_field in MMFF_VARIANTS:
        props = mmff_props if mmff_props is not None else mmff_properties(mol, force_field)
        if props is not None:
            ff = AllChem.MMFFGetMoleculeForceField(mol, props, nonBondedThresh=NONBONDED_THRESH, confId=conf_id,
                                                   ignoreInterfragInteractions=False)
            if ff is not None:
                return ff, force_field, None
        reason = "mmff_params_missing"
    elif force_field != "UFF":
        raise ValueError(f"unknown force field {force_field!r}")
    if AllChem.UFFHasAllMoleculeParams(mol):
        ff = AllChem.UFFGetMoleculeForceField(mol, confId=conf_id, ignoreInterfragInteractions=False)
        if ff is not None:
            return ff, "UFF", reason
    return None, None, "uff_params_missing" if reason is None else "no_force_field_parameters"


def _add_position_constraint(ff: Any, name: str, idx: int, max_displ: float, k: float) -> None:
    if name == "UFF":
        ff.UFFAddPositionConstraint(int(idx), float(max_displ), float(k))
    else:
        ff.MMFFAddPositionConstraint(int(idx), float(max_displ), float(k))


def minimize_with_ff(ff: Any, max_iterations: int, *, chunk: int = MINIMIZE_CHUNK,
                     plateau: Optional[float] = ENERGY_PLATEAU,
                     energy_tol: float = 1e-4, force_tol: float = 1e-3) -> Tuple[bool, int, str]:
    """Minimise in chunks until convergence, an energy plateau (a chunk gains less than
    ``plateau`` kcal/mol; ``None`` disables it) or ``max_iterations``; returns
    ``(converged, iterations, stop)`` with ``stop`` in ``converged | energy_plateau |
    max_iterations`` (a plateau counts as converged). Iterations are counted per chunk (an upper bound when the last
    chunk converges early). RDKit's BFGS keeps a dense inverse Hessian, so an iteration costs
    O(n_atoms²): with the flat-bottom restraints the force criterion is rarely met long after the
    energy has stopped moving."""
    ff.Initialize()
    done, not_converged = 0, 1
    energy = ff.CalcEnergy()
    while done < max_iterations:
        step = min(chunk, max_iterations - done)
        not_converged = ff.Minimize(maxIts=step, energyTol=energy_tol, forceTol=force_tol)
        done += step
        new = ff.CalcEnergy()
        gain, energy = energy - new, new
        if plateau is None:
            if not not_converged:
                return True, done, "converged"
        # RDKit's relative-energy test can report convergence on a stalled line search; the next
        # Minimize() call restarts BFGS, so only a chunk that no longer lowers the energy stops.
        elif gain < plateau:
            return True, done, "energy_plateau" if not_converged else "converged"
    return not not_converged, done, "converged" if not not_converged else "max_iterations"


def _point(xyz: XYZLike) -> Point3D:
    if isinstance(xyz, Point3D):
        return xyz
    return Point3D(float(xyz[0]), float(xyz[1]), float(xyz[2]))


def minimize_with_position_restraints(
    mol: Chem.Mol,
    restrained: Mapping[int, XYZLike],
    opts: MinimizationOptions,
    *,
    conf_id: int = -1,
) -> MinimizationResult:
    """Minimise ``mol`` in place with a flat-bottom position restraint on each ``restrained`` atom
    (free within ``restraint_tolerance`` of its target, then ``restraint_force_constant``).

    Restrained atoms start at their target. Returns ``skipped=True`` (and leaves the coordinates
    untouched) when ``opts.enabled`` is false or no force field has parameters for ``mol``.
    """
    t0 = time.monotonic()
    if not opts.enabled:
        return MinimizationResult(None, False, 0, None, None, len(restrained), "disabled", skipped=True)
    ff, name, reason = set_force_field(mol, opts.force_field, conf_id=conf_id)
    if ff is None:
        return MinimizationResult(None, False, 0, None, None, len(restrained), reason, skipped=True,
                                  elapsed_s=time.monotonic() - t0)
    conf = mol.GetConformer(conf_id)
    moved = False
    for idx, xyz in restrained.items():
        target = _point(xyz)
        if (conf.GetAtomPosition(int(idx)) - target).Length() > START_TOLERANCE:
            conf.SetAtomPosition(int(idx), target)
            moved = True
    if moved:   # the force field reads the positions at creation
        ff, name, reason = set_force_field(mol, name, conf_id=conf_id)
    for idx in restrained:
        _add_position_constraint(ff, name, idx, opts.restraint_tolerance, opts.restraint_force_constant)
    ff.Initialize()
    before = float(ff.CalcEnergy())
    converged, n_iter, stop = minimize_with_ff(ff, opts.max_iterations)
    return MinimizationResult(
        force_field=name, converged=converged, n_iter=n_iter, stop=stop, energy_before=before,
        energy_after=float(ff.CalcEnergy()), restrained_atoms=len(restrained), fallback_reason=reason,
        elapsed_s=time.monotonic() - t0,
    )


def minimize_movable(
    mol: Chem.Mol,
    movable: Iterable[int],
    *,
    steps: int,
    force_field: str = "MMFF94",
    mmff_props: Any = None,
    conf_id: int = -1,
) -> Tuple[Optional[float], Optional[str]]:
    """Minimise only ``movable`` atoms (every other atom is a fixed point) for ``steps`` iterations,
    in place; returns ``(energy, force field)``, or ``(None, None)`` without parameters.
    ``steps=0`` gives the single-point energy."""
    ff, name, _reason = set_force_field(mol, force_field, conf_id=conf_id, mmff_props=mmff_props)
    if ff is None:
        return None, None
    keep = set(int(i) for i in movable)
    for idx in range(mol.GetNumAtoms()):
        if idx not in keep:
            ff.AddFixedPoint(idx)
    ff.Initialize()
    if steps > 0:
        minimize_with_ff(ff, steps)
    return float(ff.CalcEnergy()), name


def displacements(mol: Chem.Mol, targets: Mapping[int, XYZLike], conf_id: int = -1) -> Dict[int, float]:
    """Distance of each atom of ``targets`` from its target position."""
    pos = mol.GetConformer(conf_id).GetPositions()
    return {
        int(i): float(np.linalg.norm(pos[int(i)] - np.array([_point(t).x, _point(t).y, _point(t).z])))
        for i, t in targets.items()
    }


def hydrogens_of(mol: Chem.Mol, atoms: Sequence[int]) -> set:
    """Hydrogens bonded to ``atoms``."""
    return {
        nb.GetIdx()
        for a in atoms
        for nb in mol.GetAtomWithIdx(int(a)).GetNeighbors()
        if nb.GetAtomicNum() == 1
    }

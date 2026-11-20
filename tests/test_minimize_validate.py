"""Restrained minimisation and post-embedding checks (plan §4.7, §4.8, §12; PR 9). No Mongo."""

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from rdkit.Geometry import Point3D

from app.lib.embedding import minimize as mz
from app.lib.embedding.minimize import (
    MinimizationResult,
    displacements,
    minimize_movable,
    minimize_with_position_restraints,
    set_force_field,
)
from app.lib.embedding.options import MinimizationOptions
from app.lib.embedding.validate import (
    check_clashes,
    check_omegas,
    check_stereo,
    check_template_rmsd,
    dihedral_deg,
)


def _embedded_h(smiles_or_seq: str, *, seq: bool = True, seed: int = 3) -> Chem.Mol:
    mol = Chem.MolFromSequence(smiles_or_seq) if seq else Chem.MolFromSmiles(smiles_or_seq)
    mol = Chem.AddHs(mol, addResidueInfo=seq)
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    return mol


def _atom(mol, resnum, name):
    return next(a.GetIdx() for a in mol.GetAtoms()
                if a.GetPDBResidueInfo().GetResidueNumber() == resnum
                and a.GetPDBResidueInfo().GetName().strip() == name)


def _heavy_targets(mol):
    conf = mol.GetConformer()
    return {a.GetIdx(): Point3D(*conf.GetAtomPosition(a.GetIdx())) for a in mol.GetAtoms() if a.GetAtomicNum() > 1}


# --------------------------------------------------------------------------
# Minimisation (§4.7)
# --------------------------------------------------------------------------

def test_mmff_minimisation_keeps_restrained_atoms_within_tolerance():
    mol = _embedded_h("AKDF")
    targets = _heavy_targets(mol)
    opts = MinimizationOptions(restraint_tolerance=0.2, restraint_force_constant=100.0, max_iterations=2000)
    res = minimize_with_position_restraints(mol, targets, opts)
    assert isinstance(res, MinimizationResult)
    assert res.force_field == "MMFF94" and res.fallback_reason is None and not res.skipped
    assert res.restrained_atoms == len(targets) and res.n_iter > 0
    assert res.energy_after < res.energy_before
    assert max(displacements(mol, targets).values()) < opts.restraint_tolerance + 0.1
    assert res.to_entry()["type"] == "minimization"


def test_zero_tolerance_with_a_stiff_restraint_barely_moves_the_atoms():
    mol = _embedded_h("AKDF")
    targets = _heavy_targets(mol)
    opts = MinimizationOptions(restraint_tolerance=0.0, restraint_force_constant=10000.0)
    minimize_with_position_restraints(mol, targets, opts)
    assert max(displacements(mol, targets).values()) < 0.05


def test_restrained_atoms_start_at_their_target():
    mol = _embedded_h("AG")
    targets = _heavy_targets(mol)
    moved = next(iter(targets))
    mol.GetConformer().SetAtomPosition(moved, targets[moved] + Point3D(3.0, 0.0, 0.0))
    minimize_with_position_restraints(mol, targets, MinimizationOptions(restraint_tolerance=0.1))
    assert displacements(mol, {moved: targets[moved]})[moved] < 0.2


def test_mmff94s_variant():
    mol = _embedded_h("AG")
    res = minimize_with_position_restraints(mol, _heavy_targets(mol), MinimizationOptions(force_field="MMFF94s"))
    assert res.force_field == "MMFF94s"


def test_uff_fallback_without_mmff_parameters():
    # Selenomethionine-like residue: MMFF has no selenium parameters, UFF has.
    mol = _embedded_h("C[Se]CC[C@H](N)C(=O)O", seq=False)
    assert not AllChem.MMFFHasAllMoleculeParams(mol)
    targets = _heavy_targets(mol)
    res = minimize_with_position_restraints(mol, targets, MinimizationOptions())
    assert res.force_field == "UFF" and res.fallback_reason == "mmff_params_missing" and not res.skipped
    assert max(displacements(mol, targets).values()) < 0.3 + 0.1


def test_minimisation_skipped_without_any_force_field(monkeypatch):
    mol = _embedded_h("C[Se]CC[C@H](N)C(=O)O", seq=False)
    before = mol.GetConformer().GetPositions()
    monkeypatch.setattr(mz.AllChem, "UFFHasAllMoleculeParams", lambda m: False)
    res = minimize_with_position_restraints(mol, _heavy_targets(mol), MinimizationOptions())
    assert res.skipped and res.force_field is None and res.fallback_reason == "no_force_field_parameters"
    assert np.allclose(mol.GetConformer().GetPositions(), before)


def test_minimisation_disabled():
    mol = _embedded_h("AG")
    res = minimize_with_position_restraints(mol, _heavy_targets(mol), MinimizationOptions(enabled=False))
    assert res.skipped and res.fallback_reason == "disabled"


def test_explicit_uff_and_unknown_force_field():
    mol = _embedded_h("AG")
    ff, name, reason = set_force_field(mol, "UFF")
    assert ff is not None and name == "UFF" and reason is None
    with pytest.raises(ValueError):
        set_force_field(mol, "AMBER")


def test_minimize_movable_moves_only_the_movable_atoms():
    mol = _embedded_h("AKDF")
    before = mol.GetConformer().GetPositions()
    movable = {_atom(mol, 2, "NZ"), _atom(mol, 2, "CE")}
    energy, name = minimize_movable(mol, movable, steps=200)
    after = mol.GetConformer().GetPositions()
    assert energy is not None and name == "MMFF94"
    moved = {i for i in range(mol.GetNumAtoms()) if np.linalg.norm(after[i] - before[i]) > 1e-6}
    assert moved and moved <= movable


# --------------------------------------------------------------------------
# Checks (§4.8)
# --------------------------------------------------------------------------

def test_stereo_check_passes_and_detects_a_mirrored_residue():
    mol = _embedded_h("AFA")
    ok = check_stereo(mol, mol)
    assert ok.passed and ok.severity == "info"
    mirror = Chem.Mol(mol)
    conf = mirror.GetConformer()
    for i in range(mirror.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, Point3D(-p.x, p.y, p.z))
    bad = check_stereo(mol, mirror)
    assert not bad.passed and bad.is_error
    assert len(bad.details["centres"]) == 3 and _atom(mol, 2, "CA") in bad.atoms
    assert bad.details["centres"][0]["expected"] != bad.details["centres"][0]["found"]


def test_stereo_check_detects_a_double_bond_isomer():
    e_mol = Chem.MolFromSmiles("C/C=C/C(=O)O")
    z_3d = _embedded_h("C/C=C\\C(=O)O", seq=False)
    res = check_stereo(Chem.AddHs(e_mol), z_3d)
    assert res.is_error and res.details["double_bonds"][0]["expected"] == "E"
    assert res.details["double_bonds"][0]["found"] == "Z"
    assert check_stereo(Chem.AddHs(Chem.MolFromSmiles("C/C=C\\C(=O)O")), z_3d).passed


def _omega_quad(mol, i):
    """CA(i), C(i), N(i+1), CA(i+1)."""
    return (_atom(mol, i, "CA"), _atom(mol, i, "C"), _atom(mol, i + 1, "N"), _atom(mol, i + 1, "CA"))


def _set_omega(mol, quad, value):
    rdMolTransforms.SetDihedralDeg(mol.GetConformer(), *quad, value)


def test_omega_check_detects_an_injected_cis_bond():
    mol = _embedded_h("AAA")
    bonds = [{"atoms": _omega_quad(mol, i), "residue": f"A{i}-A{i + 1}", "tertiary_n": False} for i in (1, 2)]
    for b in bonds:
        _set_omega(mol, b["atoms"], 180.0)
    assert check_omegas(mol, bonds, {}, 30.0).passed

    _set_omega(mol, bonds[0]["atoms"], 5.0)
    res = check_omegas(mol, bonds, {}, 30.0)
    assert res.is_error and res.details["errors"][0]["issue"] == "cis_without_template"
    assert set(bonds[0]["atoms"]) <= set(res.atoms)

    tertiary = [dict(bonds[0], tertiary_n=True), bonds[1]]
    res = check_omegas(mol, tertiary, {}, 30.0)
    assert res.severity == "warning" and res.details["warnings"][0]["issue"] == "cis_tertiary_amide"

    # With the template ω: cis is fine when the template is cis, an error when it is trans.
    assert check_omegas(mol, bonds[:1], {tuple(bonds[0]["atoms"]): 0.0}, 30.0).passed
    res = check_omegas(mol, bonds[:1], {tuple(bonds[0]["atoms"]): 179.0}, 30.0)
    assert res.is_error and res.details["errors"][0]["issue"] == "differs_from_template"


def test_omega_check_tolerance_and_planarity():
    mol = _embedded_h("AAA")
    bond = {"atoms": _omega_quad(mol, 1), "residue": "A1-A2", "tertiary_n": False}
    _set_omega(mol, bond["atoms"], 140.0)
    assert check_omegas(mol, [bond], {tuple(bond["atoms"]): 175.0}, 45.0).passed
    assert check_omegas(mol, [bond], {tuple(bond["atoms"]): 175.0}, 20.0).is_error
    res = check_omegas(mol, [bond], {}, 20.0)
    assert res.is_error and res.details["errors"][0]["issue"] == "non_planar"
    assert abs(dihedral_deg(*(mol.GetConformer().GetPositions()[a] for a in bond["atoms"])) - 140.0) < 1e-3

    # Q28: a non-planar tertiary amide (N-methyl, X-Pro) is a warning, not an error.
    res = check_omegas(mol, [dict(bond, tertiary_n=True)], {}, 20.0)
    assert res.severity == "warning" and not res.is_error
    assert res.details["warnings"][0]["issue"] == "non_planar_tertiary_amide" and res.atoms == []


def test_clash_check_detects_an_injected_overlap():
    mol = _embedded_h("AKDFA")
    res = check_clashes(mol, factor=0.7, severe_factor=0.5)
    assert res.passed, res.details
    a, b = _atom(mol, 1, "CB"), _atom(mol, 5, "CB")
    target = mol.GetConformer().GetAtomPosition(b)
    mol.GetConformer().SetAtomPosition(a, target + Point3D(1.0, 0.0, 0.0))
    res = check_clashes(mol, factor=0.7, severe_factor=0.5)
    assert res.is_error and res.details["n_severe"] >= 1
    assert {a, b} <= set(res.atoms) and res.details["worst"][0]["severity"] == "error"
    mol.GetConformer().SetAtomPosition(a, target + Point3D(2.2, 0.0, 0.0))
    res = check_clashes(mol, factor=0.7, severe_factor=0.5)
    assert res.severity == "warning" and res.details["n_severe"] == 0 and not res.atoms


def test_clash_check_ignores_close_bonded_neighbours():
    mol = _embedded_h("G")
    assert check_clashes(mol, factor=1.0, severe_factor=0.9).passed


def test_template_rmsd_check():
    mol = _embedded_h("AG")
    targets = _heavy_targets(mol)
    res = check_template_rmsd(mol, targets, tolerance=0.3)
    assert res.passed and res.details["rmsd"] == 0.0
    i = next(iter(targets))
    mol.GetConformer().SetAtomPosition(i, targets[i] + Point3D(0.7, 0.0, 0.0))
    res = check_template_rmsd(mol, targets, tolerance=0.3)
    assert res.severity == "warning" and res.details["max_displacement"] == pytest.approx(0.7, abs=1e-3)
    assert check_template_rmsd(mol, {}, tolerance=0.3).details["n_atoms"] == 0

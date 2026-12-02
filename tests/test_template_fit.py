"""Per-residue fit of a conformer on its template (template-viewer step 3, plan §2.3).

Units on hand-built plans (no Mongo); the service cases are in ``test_local_rebuild.py`` and
``test_template_mode_b.py`` style, through ``generate_conformer_from_template``.
"""

from __future__ import annotations

import math

import pytest
from rdkit import Chem
from rdkit.Geometry import Point3D

from app.lib.embedding.rebuild_plan import FragmentSpec, RebuildPlan, ResidueAction, ResidueUnit
from app.lib.embedding.template_fit import fit_bin, template_fit


def _mol(n_atoms: int) -> Chem.Mol:
    """A chain of ``n_atoms`` carbons, atom i at (i, 0, 0)."""
    mol = Chem.RWMol(Chem.MolFromSmiles("C" * n_atoms))
    conf = Chem.Conformer(n_atoms)
    for i in range(n_atoms):
        conf.SetAtomPosition(i, Point3D(float(i), 0.0, 0.0))
    mol.AddConformer(conf, assignId=True)
    return mol.GetMol()


def _on(i: int, dy: float = 0.0):
    return (float(i), dy, 0.0)


def _unit(g, atoms, *, action=ResidueAction.KEEP, reasons=(), coords=None, backbone_unchanged=True):
    bb = dict(zip(("N", "CA", "C", "O"), atoms[:4]))
    return ResidueUnit(
        chain=0, index=g, label=f"X{g + 1}", atom_indices=list(atoms), backbone=bb,
        action=action, reasons=list(reasons), backbone_unchanged=backbone_unchanged,
        template_coords=dict(coords or {}), global_index=g,
    )


def _plan(units, fragments=()):
    return RebuildPlan(
        mode="local_rebuild", requested_mode="local_rebuild", route_reasons=[], units=list(units),
        fragments=list(fragments), crosslinks=[], circular_chains=[], rebuild_fraction=0.0,
        max_rebuild_fraction=1.0, flank_size=2, anchor_atom_set="backbone",
    )


@pytest.fixture
def setup():
    mol = _mol(15)
    # Residue 0, kept: backbone exact, side-chain atom 4 off by 1 Å.
    kept = _unit(0, [0, 1, 2, 3, 4], coords={**{i: _on(i) for i in range(4)}, 4: _on(4, 1.0)})
    # Residue 1, side chain changed by the user: backbone (5-8) off by 0.2 Å, side-chain atom 9
    # matched but far away; it must not count (decision Q6).
    edited = _unit(1, [5, 6, 7, 8, 9], action=ResidueAction.REBUILD_SIDECHAIN, reasons=["sidechain_changed"],
                   coords={**{i: _on(i, 0.2) for i in range(5, 9)}, 9: _on(9, 5.0)})
    # Residue 2, rebuilt because the template misses atoms (not an edit): side chain counted.
    incomplete = _unit(2, [10, 11, 12], action=ResidueAction.REBUILD_SIDECHAIN, reasons=["missing_atoms"],
                       coords={10: _on(10), 11: _on(11), 12: _on(12, 2.0)})
    unmapped = _unit(3, [13, 14], action=ResidueAction.UNMAPPED)
    frag = FragmentSpec(fragment_id="F1", chains=[0], residue_indices=[1, 2], target_residues=[1, 2])
    return mol, _plan([kept, edited, incomplete, unmapped], [frag])


def _res(fit, g):
    return next(r for r in fit["residues"] if r["global_index"] == g)


def test_kept_residue_has_backbone_and_side_chain(setup):
    mol, plan = setup
    fit = template_fit(mol, plan, pipeline_mode="local_rebuild")
    r = _res(fit, 0)
    assert r["backbone"] == {"n": 4, "rmsd": 0.0, "max": 0.0}
    assert r["side_chain"] == {"n": 1, "rmsd": 1.0, "max": 1.0}
    assert r["worst_atom"]["distance"] == 1.0
    assert not r["edited"] and not r["rebuilt"] and r["action"] == "keep"
    assert r["deviation"] == 1.0 and r["bin"] == "fair"


def test_edited_residue_is_backbone_only(setup):
    mol, plan = setup
    r = _res(template_fit(mol, plan, pipeline_mode="local_rebuild"), 1)
    assert r["edited"] and r["rebuilt"]
    assert r["backbone"]["n"] == 4 and r["backbone"]["rmsd"] == pytest.approx(0.2)
    assert r["side_chain"] is None
    assert r["bin"] == "good" and r["reasons"] == ["sidechain_changed"]


def test_incomplete_template_residue_keeps_its_side_chain(setup):
    mol, plan = setup
    r = _res(template_fit(mol, plan, pipeline_mode="local_rebuild"), 2)
    assert not r["edited"] and r["rebuilt"]
    # Atoms 10, 11, 12 are N, CA, C here; the side chain has no matched atom.
    assert r["backbone"]["n"] == 3 and r["backbone"]["max"] == 2.0
    assert r["side_chain"] is None and r["bin"] == "fair"      # bins on RMSD (1.15 Å), not the max


def test_unmapped_residue_has_no_distances(setup):
    mol, plan = setup
    r = _res(template_fit(mol, plan, pipeline_mode="local_rebuild"), 3)
    assert r["backbone"] is None and r["side_chain"] is None and r["worst_atom"] is None
    assert r["bin"] is None and r["action"] == "unmapped"


def test_global_numbers(setup):
    mol, plan = setup
    fit = template_fit(mol, plan, pipeline_mode="local_rebuild")
    # Backbone pairs: 4 exact, 4 at 0.2, 2 exact + 1 at 2.0 -> 11 pairs.
    bb = fit["backbone"]
    assert bb["n"] == 11 and bb["max"] == 2.0
    assert bb["rmsd"] == pytest.approx(math.sqrt((4 * 0.04 + 4.0) / 11), abs=1e-3)
    assert fit["side_chain"] == {"n": 1, "rmsd": 1.0, "max": 1.0}
    assert fit["focus"]["n_residues"] == 2                    # residues 1 (edited, rebuilt) and 2 (rebuilt)
    assert fit["focus"]["backbone"]["n"] == 7
    assert fit["counts"] == {"keep": 1, "rebuild_sidechain": 2, "unmapped": 1}
    assert fit["pipeline_mode"] == "local_rebuild" and fit["n_residues"] == 4
    # Kept atoms (fixed_coords): residue 0 whole, backbone of 1 and 2 (backbone_unchanged).
    assert fit["kept"]["n"] == 5 + 4 + 3


def test_nothing_is_rebuilt_in_mode_b(setup):
    mol, plan = setup
    fit = template_fit(mol, plan, pipeline_mode="global_restrained")
    assert not any(r["rebuilt"] for r in fit["residues"])
    assert fit["focus"]["n_residues"] == 1                    # only the edited residue


def test_fit_bins():
    assert fit_bin(None) is None
    assert fit_bin(0.49) == "good" and fit_bin(0.5) == "fair"
    assert fit_bin(1.49) == "fair" and fit_bin(1.5) == "poor"


def test_a_different_residue_type_counts_as_edited():
    from app.lib.embedding.template_fit import is_edited
    from app.lib.embedding.template_model import TemplateResidue

    tmpl = TemplateResidue(chain_id="A", resid=6, icode="", resname="ALA", observed=True)
    unit = _unit(5, [0, 1, 2, 3, 4], action=ResidueAction.REBUILD_SIDECHAIN, reasons=["missing_atoms"])
    unit.template, unit.resname = tmpl, "PHE"
    assert is_edited(unit)
    unit.resname = "ALA"                       # same type: the template residue is incomplete
    assert not is_edited(unit)
    unit.action, unit.resname = ResidueAction.KEEP, "PHE"
    assert not is_edited(unit)

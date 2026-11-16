"""Lock the RDKit distance-geometry behaviours the embedding pipeline relies on.

If one of these tests fails after an RDKit upgrade, revisit
``app/lib/embedding/capabilities.py`` and ``docs/dev/work/embedding-refactor/plan.md`` (§1.6).
"""

from __future__ import annotations

import copy

import numpy as np
import pytest
import rdkit
from rdkit import Chem
from rdkit.Chem import rdDistGeom
from rdkit.Geometry import Point3D

from app.lib.embedding.capabilities import (
    BOUNDS_INCONSISTENT,
    EXCEEDED_TIMEOUT,
    failure_counts,
    get_capabilities,
)

# Ala-Pro-Phe-Ala: small chiral peptide with a tertiary amide.
PEPTIDE_SMILES = "N[C@@H](C)C(=O)N1CCC[C@H]1C(=O)N[C@@H](Cc1ccccc1)C(=O)N[C@@H](C)C(=O)O"
MIN_RDKIT = (2025, 9)


def _version_tuple(version: str) -> tuple[int, int]:
    year, month = version.split(".")[:2]
    return int(year), int(month)


def _peptide() -> Chem.Mol:
    return Chem.AddHs(Chem.MolFromSmiles(PEPTIDE_SMILES))


def _mirrored_heavy_coord_map(mol: Chem.Mol) -> dict[int, Point3D]:
    """Heavy-atom coordinates of the mirror image: every stereocentre conflicts with the graph."""
    ref = Chem.Mol(mol)
    assert rdDistGeom.EmbedMolecule(ref, randomSeed=3) == 0
    conf = ref.GetConformer()
    cmap = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() > 1:
            p = conf.GetAtomPosition(atom.GetIdx())
            cmap[atom.GetIdx()] = Point3D(-p.x, p.y, p.z)
    return cmap


def _tracked_params(seed: int = 11, max_iterations: int = 20) -> rdDistGeom.EmbedParameters:
    params = rdDistGeom.ETKDGv3()
    params.trackFailures = True
    params.maxIterations = max_iterations
    params.randomSeed = seed
    return params


def test_capabilities_describe_installed_rdkit():
    caps = get_capabilities()
    params = rdDistGeom.ETKDGv3()

    assert caps.version == rdkit.__version__
    assert caps.has_timeout == hasattr(params, "timeout")
    # The counts vector is empty until a tracked call has run.
    assert len(params.GetFailureCounts()) == 0
    params.trackFailures = True
    rdDistGeom.EmbedMolecule(_peptide(), params)
    assert len(caps.failure_causes) == len(params.GetFailureCounts())
    assert caps.failure_causes[0] == "INITIAL_COORDS"
    assert caps.has_exceeded_timeout_cause == (EXCEEDED_TIMEOUT in caps.failure_causes)
    assert set(caps.to_dict()) >= {"version", "has_timeout", "failure_causes"}


def test_installed_rdkit_meets_minimum_pin():
    caps = get_capabilities()
    assert _version_tuple(caps.version) >= MIN_RDKIT, (
        f"RDKit {caps.version} is older than the pinned minimum {MIN_RDKIT}"
    )
    assert caps.has_timeout
    assert caps.has_exceeded_timeout_cause
    assert caps.strict_param_attributes


def test_no_progress_callback_is_exposed():
    # The pipeline relies on its own ticker thread for live progress.
    assert get_capabilities().has_progress_callback is False


def test_failure_counts_are_reset_at_each_call():
    mol = _peptide()
    params = _tracked_params()
    params.SetCoordMap(_mirrored_heavy_coord_map(mol))

    rdDistGeom.EmbedMolecule(Chem.Mol(mol), params)
    first = failure_counts(params)
    rdDistGeom.EmbedMolecule(Chem.Mol(mol), params)
    second = failure_counts(params)

    assert sum(first.values()) > 0
    assert second == first  # accumulation would double the counts

    params.SetCoordMap({})
    assert rdDistGeom.EmbedMolecule(Chem.Mol(mol), params) == 0
    assert failure_counts(params) == {}


def test_multiple_confs_counts_aggregate_within_one_call_only():
    mol = _peptide()
    params = _tracked_params()
    params.SetCoordMap(_mirrored_heavy_coord_map(mol))

    rdDistGeom.EmbedMolecule(Chem.Mol(mol), params)
    single = sum(failure_counts(params).values())
    rdDistGeom.EmbedMultipleConfs(Chem.Mol(mol), 4, params)
    first_multi = failure_counts(params)
    rdDistGeom.EmbedMultipleConfs(Chem.Mol(mol), 4, params)

    assert sum(first_multi.values()) > single
    assert failure_counts(params) == first_multi


def test_smoothing_rejection_fails_with_zero_counts():
    """Signature recorded as the synthetic BOUNDS_INCONSISTENT cause."""
    mol = _peptide()
    params = _tracked_params()
    params.SetCoordMap({0: Point3D(0, 0, 0), 1: Point3D(0.3, 0, 0), 2: Point3D(10, 0, 0)})

    assert rdDistGeom.EmbedMolecule(Chem.Mol(mol), params) == -1
    assert failure_counts(params) == {}
    assert BOUNDS_INCONSISTENT not in get_capabilities().failure_causes


def test_failure_counts_full_vector_uses_cause_names():
    params = _tracked_params()
    rdDistGeom.EmbedMolecule(_peptide(), params)
    counts = failure_counts(params, nonzero_only=False)
    assert tuple(counts) == get_capabilities().failure_causes
    assert all(v == 0 for v in counts.values())


@pytest.mark.parametrize("multi", [False, True])
def test_track_failures_does_not_change_sampling(multi):
    coords = []
    for track in (False, True):
        mol = _peptide()
        params = rdDistGeom.ETKDGv3()
        params.randomSeed = 1234
        params.useRandomCoords = True
        params.trackFailures = track
        if multi:
            assert len(rdDistGeom.EmbedMultipleConfs(mol, 3, params)) == 3
        else:
            assert rdDistGeom.EmbedMolecule(mol, params) == 0
        coords.append(np.array([c.GetPositions() for c in mol.GetConformers()]))
    np.testing.assert_array_equal(coords[0], coords[1])


def test_embed_parameters_cannot_be_copied():
    """Hence the parameter factory must build a fresh object for every call."""
    with pytest.raises(RuntimeError):
        copy.deepcopy(rdDistGeom.ETKDGv3())

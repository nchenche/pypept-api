from __future__ import annotations

from rdkit import Chem

from app.services.molecules_service import cap_dummy_mol
from app.services.molecules_service import _force_invert_v2000_wedge_stereo


def _parse_sd_tag(block: str, tag: str) -> str | None:
    needle = f">  <{tag}>"
    lines = block.splitlines()
    for i, line in enumerate(lines):
        if line.strip() == needle:
            # next non-empty line is the value (SDF convention)
            if i + 1 < len(lines):
                return lines[i + 1].strip()
    return None


def _parse_list_tag(block: str, tag: str) -> list[str]:
    val = _parse_sd_tag(block, tag)
    if not val:
        return []
    return [x.strip() for x in val.split(",")]


def _cap_from_molblock(molblock: str) -> Chem.Mol:
    mol = Chem.MolFromMolBlock(molblock, sanitize=True, removeHs=False)
    assert mol is not None

    leaving = _parse_list_tag(molblock, "m_Rgroups")
    group_idx_raw = _parse_list_tag(molblock, "m_RgroupIdx")

    # Normalize to the service's expected lists.
    leaving_idx: list[str | None] = [None if x in {"", "None"} else x for x in leaving]
    group_idx: list[int | None] = [None if x in {"", "None"} else int(x) for x in group_idx_raw]

    capped = cap_dummy_mol(mol, group_idx=group_idx, leaving_idx=leaving_idx)
    Chem.AssignStereochemistry(capped, cleanIt=True, force=True)
    return capped


def _has_any_wedge_stereo(molblock: str) -> bool:
    for line in molblock.splitlines():
        parts = line.split()
        if len(parts) >= 4 and parts[0].isdigit() and parts[1].isdigit():
            try:
                stereo = int(parts[3])
            except Exception:
                continue
            if stereo in {1, 6}:
                return True
    return False


def _flip(cip: str) -> str:
    return "R" if cip == "S" else "S"


def test_stereo_analyze_and_apply_alanine(client):
    # Dummy alanine: N-substituted dummy (isotope 11) and acid dummy (isotope 5)
    smiles = "C[C@H](N[11*])C(=O)[5*]"
    form = {
        "name": "Alanine",
        "symbol": "A",
        "selectType": "aa",
        "selectSubType": "natural",
        # isotope 11 -> label R1, leaving H
        "groupLabel_11": "1",
        "groupLeaving_11": "H",
        # isotope 5 -> label R2, leaving OH
        "groupLabel_5": "2",
        "groupLeaving_5": "OH",
    }

    res = client.post("/api/molecules/stereo/analyze", json={"smiles": smiles, "form": form})
    assert res.status_code == 200
    body = res.get_json()["data"]
    centers = body["centers"]
    svg = body["svg"]

    assert "<svg" in svg
    assert len(centers) == 1

    atom_idx = int(centers[0]["atom_idx"])
    cip = str(centers[0]["cip"]).upper()
    assert cip in {"R", "S"}

    # Flip stereochemistry.
    res2 = client.post(
        "/api/molecules/stereo/apply",
        json={"smiles": smiles, "form": form, "stereo": {str(atom_idx): _flip(cip)}},
    )
    assert res2.status_code == 200
    molblock = res2.get_json()["data"]["molblock"]

    assert "M  RGP" in molblock
    assert " R#" in molblock
    assert "$$$$" in molblock
    assert _has_any_wedge_stereo(molblock)

    # /stereo/apply intentionally returns a molblock with wedge stereo flags inverted
    # for downstream-tool compatibility. To validate the stereochemistry we asked
    # the backend to enforce, invert back before re-parsing.
    molblock_uninverted = _force_invert_v2000_wedge_stereo(molblock)
    capped = _cap_from_molblock(molblock_uninverted)
    cip_map = dict(Chem.FindMolChiralCenters(capped, includeUnassigned=True))
    assert cip_map.get(atom_idx) == _flip(cip)


def test_stereo_apply_threonine_two_centers(client):
    # Threonine-like core with two stereocenters and two attachment dummies.
    smiles = "C[C@H](O)[C@H](N[11*])C(=O)[5*]"
    form = {
        "name": "Threonine",
        "symbol": "T",
        "selectType": "aa",
        "selectSubType": "natural",
        "groupLabel_11": "1",
        "groupLeaving_11": "H",
        "groupLabel_5": "2",
        "groupLeaving_5": "OH",
    }

    res = client.post("/api/molecules/stereo/analyze", json={"smiles": smiles, "form": form})
    assert res.status_code == 200
    body = res.get_json()["data"]
    centers = body["centers"]
    assert len(centers) == 2

    target = {str(c["atom_idx"]): _flip(str(c["cip"]).upper()) for c in centers}

    res2 = client.post(
        "/api/molecules/stereo/apply",
        json={"smiles": smiles, "form": form, "stereo": target},
    )
    assert res2.status_code == 200
    molblock = res2.get_json()["data"]["molblock"]

    assert "M  RGP" in molblock
    assert _has_any_wedge_stereo(molblock)

    molblock_uninverted = _force_invert_v2000_wedge_stereo(molblock)
    capped = _cap_from_molblock(molblock_uninverted)
    cip_map = dict(Chem.FindMolChiralCenters(capped, includeUnassigned=True))

    for k, v in target.items():
                assert cip_map.get(int(k)) == v


def test_force_invert_v2000_bond_stereo_helper():
        # Minimal V2000-like block (counts + 7 atom lines + 6 bond lines + M  END)
        base = """\
         RDKit          2D

    7  6  0  0  0  0  0  0  0  0999 V2000
        0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2  1  1  0
    1  3  1  0
    3  4  1  0
    4  7  1  0
    3  5  1  1
    5  6  1  6
M  END
"""

        flipped = _force_invert_v2000_wedge_stereo(base)
        assert "  3  5  1  6" in flipped
        assert "  5  6  1  1" in flipped
        assert "  3  5  1  1" not in flipped
        assert "  5  6  1  6" not in flipped

        flipped_back = _force_invert_v2000_wedge_stereo(flipped)
        assert "  3  5  1  1" in flipped_back
        assert "  5  6  1  6" in flipped_back


def test_stereo_preview_updates_svg_and_cip(client):
    smiles = "C[C@H](N[11*])C(=O)[5*]"
    form = {
        "name": "Alanine",
        "symbol": "A",
        "selectType": "aa",
        "selectSubType": "natural",
        "groupLabel_11": "1",
        "groupLeaving_11": "H",
        "groupLabel_5": "2",
        "groupLeaving_5": "OH",
    }

    res = client.post("/api/molecules/stereo/analyze", json={"smiles": smiles, "form": form})
    assert res.status_code == 200
    centers = res.get_json()["data"]["centers"]
    assert len(centers) == 1

    atom_idx = int(centers[0]["atom_idx"])
    cip = str(centers[0]["cip"]).upper()

    res2 = client.post(
        "/api/molecules/stereo/preview",
        json={"smiles": smiles, "form": form, "stereo": {str(atom_idx): _flip(cip)}},
    )
    assert res2.status_code == 200
    body = res2.get_json()["data"]
    assert "<svg" in body["svg"]
    assert body["centers"][0]["atom_idx"] == atom_idx
    assert str(body["centers"][0]["cip"]).upper() == _flip(cip)

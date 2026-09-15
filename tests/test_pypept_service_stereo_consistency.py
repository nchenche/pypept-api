from __future__ import annotations

from rdkit import Chem

from app.services.pypept_service import generate_2d_depiction


def _chiral_signature(mol: Chem.Mol) -> list[tuple[int, str]]:
    return Chem.FindMolChiralCenters(
        mol,
        includeUnassigned=True,
        includeCIP=True,
    )


def test_abu_stereo_consistent_between_protonation_modes() -> None:
    _, _, non_protonated = generate_2d_depiction(
        sequence="Abu",
        is_protonated=False,
    )
    _, _, protonated = generate_2d_depiction(
        sequence="Abu",
        is_protonated=True,
    )

    assert _chiral_signature(non_protonated) == _chiral_signature(protonated)

    inchi_non = non_protonated.GetProp("InChI")
    inchi_prot = protonated.GetProp("InChI")

    # Both branches should encode identical stereo in the InChI layers.
    assert "/t" in inchi_non and "/m" in inchi_non
    assert "/t" in inchi_prot and "/m" in inchi_prot
    assert inchi_non.split("/t", 1)[1] == inchi_prot.split("/t", 1)[1]

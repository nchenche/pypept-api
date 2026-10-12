from io import BytesIO
from types import SimpleNamespace

import pytest
from flask import Flask
from rdkit import Chem
from rdkit.Chem import AllChem

from app.api.pypept import bp
from app.services import pypept_service
from app.tasks import conformer_tasks


def _make_mol(title="", *, is_3d=False):
    mol = Chem.MolFromSmiles("CCO")
    mol.SetProp("_Name", title)
    if is_3d:
        mol = Chem.AddHs(mol)
        assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
    return mol


def _assert_sdf(sdf, expected, title, *, is_3d=False):
    assert sdf == expected
    assert sdf.splitlines()[0] == title
    assert "V2000" in sdf.splitlines()[3]
    parsed = next(Chem.ForwardSDMolSupplier(BytesIO(sdf.encode())))
    assert parsed is not None
    assert parsed.GetNumAtoms() == 3
    assert parsed.GetConformer().Is3D() == is_3d


def test_molecular_properties_preserve_strings_and_numeric_types():
    mol = _make_mol()
    mol.SetProp("SDF3D", Chem.MolToMolBlock(mol))
    mol.SetProp("note", "  leading and trailing whitespace \n")
    mol.SetIntProp("count", 3)
    mol.SetDoubleProp("score", 1.5)

    props = pypept_service.get_molecular_properties(mol)

    assert props["SDF3D"] == mol.GetProp("SDF3D")
    assert props["note"] == mol.GetProp("note")
    assert props["count"] == 3
    assert isinstance(props["count"], int)
    assert props["score"] == 1.5
    assert isinstance(props["score"], float)


@pytest.mark.parametrize("title", ["", "ethanol"])
def test_2d_response_preserves_sdf_header(monkeypatch, title):
    mol = _make_mol(title)
    monkeypatch.setattr(pypept_service, "format_to", lambda **kwargs: ("HELM", None))
    pypept_service.setup_molecular_properties_2d(mol, "test")
    expected = mol.GetProp("SDF2")
    monkeypatch.setattr(
        pypept_service,
        "generate_2d_depiction",
        lambda **kwargs: ("<svg/>", SimpleNamespace(monomers=[]), mol),
    )
    app = Flask(__name__)
    app.register_blueprint(bp, url_prefix="/api/core")

    response = app.test_client().get("/api/core/molecules/depiction/2d?sequence=test")

    assert response.status_code == 200
    _assert_sdf(response.get_json()["data"]["sdf"], expected, title)


@pytest.mark.parametrize("title", ["", "ethanol"])
@pytest.mark.parametrize(
    ("task_name", "service_name"),
    [
        ("generate_conformer_task", "generate_conformer"),
        ("generate_conformer_from_template_task", "generate_conformer_from_template"),
    ],
)
def test_3d_jobs_preserve_sdf_header(monkeypatch, title, task_name, service_name):
    mol = _make_mol(title, is_3d=True)
    monkeypatch.setattr(
        pypept_service, "_export_with_pybel", lambda **kwargs: ("", "", "")
    )
    pypept_service.setup_molecular_properties(mol, "test")
    expected = mol.GetProp("SDF3D")
    monkeypatch.setattr(
        pypept_service, service_name, lambda **kwargs: (True, mol)
    )
    updates = []
    monkeypatch.setattr(
        conformer_tasks, "update_job", lambda **kwargs: updates.append(kwargs)
    )
    monkeypatch.setattr(
        conformer_tasks, "_record_conformer_completed", lambda *args, **kwargs: None
    )

    getattr(conformer_tasks, task_name).run("job", {"biln": "test"})

    result = updates[-1]
    assert result["state"] == "success"
    _assert_sdf(
        result["result_ref"]["properties"]["SDF3D"], expected, title, is_3d=True
    )

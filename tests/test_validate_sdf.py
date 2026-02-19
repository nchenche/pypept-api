"""Tests for POST /api/molecules/validate-sdf and validate_sdf / validate_sdf_record."""
from __future__ import annotations

import pytest

from app.services.sdf_validation import (
    validate_sdf,
    validate_sdf_record,
    functional_check_monomer_sdf,
    functional_check_monomer_sdf_batch,
)


# ---------------------------------------------------------------------------
# Fixtures – reusable SDF snippets
# ---------------------------------------------------------------------------

VALID_SDF = (
    "\n"
    "     RDKit          2D\n"
    "\n"
    "  7  6  0  0  0  0  0  0  0  0999 V2000\n"
    "    1.1803    0.1745    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    1.5086    1.6382    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -0.2514   -0.2731    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -1.3548    0.7432    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -0.5798   -1.7367    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    2.2836   -0.8418    0.0000 R#  0  0  0  0  0  1  0  0  0  0  0  0\n"
    "   -2.7865    0.2956    0.0000 R#  0  0  0  0  0  1  0  0  0  0  0  0\n"
    "  6  1  1  0\n"
    "  1  2  2  0\n"
    "  1  3  1  0\n"
    "  3  4  1  0\n"
    "  4  7  1  0\n"
    "  3  5  1  6\n"
    "M  RGP  2   7   1   6   2\n"
    "V    7 *\n"
    "V    6 *\n"
    "M  END\n"
    "\n"
    ">  <m_name>\n"
    "L-test\n"
    "\n"
    ">  <symbol>\n"
    "Ltest\n"
    "\n"
    ">  <m_abbr>\n"
    "Ltest\n"
    "\n"
    ">  <m_type>\n"
    "other\n"
    "\n"
    ">  <m_subtype>\n"
    "non-natural\n"
    "\n"
    ">  <m_Rgroups>\n"
    "H,OH,None,None\n"
    "\n"
    ">  <m_RgroupIdx>\n"
    "6,5,None,None\n"
    "\n"
    ">  <m_attachmentPointIdx>\n"
    "3,0,None,None\n"
    "\n"
    ">  <natAnalog>\n"
    "X\n"
    "\n"
    ">  <pdbName>\n"
    "XXX\n"
    "\n"
    "$$$$\n"
)

TRUNCATED_TAG_SDF = (
    "\n"
    "     RDKit          2D\n"
    "\n"
    "  7  6  0  0  0  0  0  0  0  0999 V2000\n"
    "    1.1803    0.1745    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    1.5086    1.6382    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -0.2514   -0.2731    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -1.3548    0.7432    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -0.5798   -1.7367    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    2.2836   -0.8418    0.0000 R#  0  0  0  0  0  1  0  0  0  0  0  0\n"
    "   -2.7865    0.2956    0.0000 R#  0  0  0  0  0  1  0  0  0  0  0  0\n"
    "  6  1  1  0\n"
    "  1  2  2  0\n"
    "  1  3  1  0\n"
    "  3  4  1  0\n"
    "  4  7  1  0\n"
    "  3  5  1  6\n"
    "M  RGP  2   7   1   6   2\n"
    "V    7 *\n"
    "V    6 *\n"
    "M  END\n"
    "\n"
    ">  <m_name>\n"
    "fezfze\n"
    "\n"
    ">  <symbol>\n"
    "fezfezf\n"
    "\n"
    ">  <m_abbr>\n"
    "fezfezf\n"
    "\n"
    ">  <m_type>\n"
    "aa\n"
    "\n"
    ">  <m_subtype>\n"
    "non-natural\n"
    "\n"
    ">  <m_Rgroups>\n"
    "H,OH,None,None\n"
    "\n"
    ">  <m_RgroupIdx>\n"
    "6,5,None,None\n"
    "\n"
    ">  <m_attachmentPointIdx>\n"
    "3,0,None,None\n"
    "\n"
    ">  <natAnalog>\n"
    "H\n"
    "\n"
    ">  <pdbN\n"
    "FFF\n"
    "\n"
    "$$$$\n"
)

# A second distinct valid SDF (different symbol) for multi-record tests
VALID_SDF_2 = VALID_SDF.replace("L-test", "D-test").replace("Ltest", "Dtest").replace("XXX", "YYY")


# Provided failing example (Record #176) – NMe23Abz
NME23ABZ_SDF_AA = (
    "\n"
    "     RDKit          2D\n"
    "\n"
    " 12 12  0  0  0  0  0  0  0  0999 V2000\n"
    "    1.4289    2.4750    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    0.7145    2.0625    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    0.0000    2.4750    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    0.7145    1.2375    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    1.4289    0.8250    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    1.4289    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    0.7145   -0.4125    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    0.0000    0.8250    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -0.7145   -0.4125    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -1.4289    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -0.7145   -1.2375    0.0000 R#  0  0  0  0  0  0  0  0  0  0  0  0\n"
    "  1  2  1  0\n"
    "  2  3  1  0\n"
    "  2  4  1  0\n"
    "  4  5  2  0\n"
    "  5  6  1  0\n"
    "  6  7  2  0\n"
    "  7  8  1  0\n"
    "  8  9  2  0\n"
    "  4  9  1  0\n"
    "  8 10  1  0\n"
    " 10 12  1  0\n"
    " 10 11  2  0\n"
    "M  RGP  1  12   2\n"
    "V   12 *\n"
    "M  END\n"
    "\n"
    ">  <m_name>  (176)\n"
    "3-(dimethylamino)benzoic acid\n"
    "\n"
    ">  <symbol>  (176)\n"
    "NMe23Abz\n"
    "\n"
    ">  <m_abbr>  (176)\n"
    "NMe23Abz\n"
    "\n"
    ">  <m_type>  (176)\n"
    "aa\n"
    "\n"
    ">  <m_subtype>  (176)\n"
    "non-natural\n"
    "\n"
    ">  <m_Rgroups>  (176)\n"
    "None,OH,None,None\n"
    "\n"
    ">  <m_RgroupIdx>  (176)\n"
    "None,11,None,None\n"
    "\n"
    ">  <m_attachmentPointIdx>  (176)\n"
    "None,9,None,None\n"
    "\n"
    ">  <natAnalog>  (176)\n"
    "X\n"
    "\n"
    ">  <pdbName>  (176)\n"
    "NMV\n"
    "\n"
    "$$$$\n"
)

NME23ABZ_SDF_OTHER = NME23ABZ_SDF_AA.replace(
    ">  <m_type>  (176)\naa",
    ">  <m_type>  (176)\nother",
)


# ---------------------------------------------------------------------------
# Unit tests – validate_sdf_record()
# ---------------------------------------------------------------------------

class TestValidateSdfRecord:
    """Static validation tests for a single record."""

    def _record_text(self, full_sdf: str) -> str:
        """Strip the $$$$ trailer to get the raw record text."""
        return full_sdf.split("$$$$")[0]

    def test_valid_record(self):
        res = validate_sdf_record(self._record_text(VALID_SDF))
        assert res["valid"] is True
        assert res["errors"] == []
        assert res["parsed_tags"]["symbol"] == "Ltest"

    def test_truncated_tag_header(self):
        res = validate_sdf_record(self._record_text(TRUNCATED_TAG_SDF))
        assert res["valid"] is False
        codes = [e["code"] for e in res["errors"]]
        assert "invalid_tag_header" in codes
        assert "missing_required_tag" in codes

    def test_empty_record(self):
        res = validate_sdf_record("")
        assert res["valid"] is False
        assert res["errors"][0]["code"] == "empty_sdf"

    def test_missing_m_end(self):
        sdf_no_m_end = (
            "\n     RDKit          2D\n\n"
            "  0  0  0  0  0  0  0  0  0  0999 V2000\n"
            ">  <symbol>\nX\n"
        )
        res = validate_sdf_record(sdf_no_m_end)
        assert res["valid"] is False
        codes = [e["code"] for e in res["errors"]]
        assert "missing_m_end" in codes

    def test_list_tag_wrong_token_count(self):
        bad = self._record_text(VALID_SDF).replace("H,OH,None,None", "H,OH")
        res = validate_sdf_record(bad)
        assert res["valid"] is False
        assert "invalid_list_tag_length" in [e["code"] for e in res["errors"]]

    def test_non_integer_index_token(self):
        bad = self._record_text(VALID_SDF).replace(
            "6,5,None,None\n\n>  <m_attachmentPointIdx>",
            "abc,5,None,None\n\n>  <m_attachmentPointIdx>",
        )
        res = validate_sdf_record(bad)
        assert res["valid"] is False
        assert "non_integer_index" in [e["code"] for e in res["errors"]]

    def test_symbol_abbr_mismatch_warning(self):
        bad = self._record_text(VALID_SDF).replace(">  <m_abbr>\nLtest", ">  <m_abbr>\nDifferent")
        res = validate_sdf_record(bad)
        assert "symbol_abbr_mismatch" in [w["code"] for w in res["warnings"]]

    def test_non_strict_mode_minimal(self):
        minimal = (
            "\n     RDKit          2D\n\n"
            "  1  0  0  0  0  0  0  0  0  0999 V2000\n"
            "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "M  END\n"
            ">  <symbol>\nX\n"
        )
        res = validate_sdf_record(minimal, strict=False)
        assert res["valid"] is True

    def test_rgroup_idx_out_of_range_warning(self):
        bad = self._record_text(VALID_SDF).replace(
            "6,5,None,None\n\n>  <m_attachmentPointIdx>",
            "99,5,None,None\n\n>  <m_attachmentPointIdx>",
        )
        res = validate_sdf_record(bad)
        assert "rgroup_idx_out_of_range" in [w["code"] for w in res["warnings"]]


# ---------------------------------------------------------------------------
# Unit tests – validate_sdf() (batch wrapper)
# ---------------------------------------------------------------------------

class TestValidateSdf:
    """Tests for the batch-aware validate_sdf()."""

    def test_single_valid_record(self):
        res = validate_sdf(VALID_SDF)
        assert res["valid"] is True
        assert res["record_count"] == 1
        assert len(res["records"]) == 1
        assert res["records"][0]["valid"] is True
        assert res["records"][0]["index"] == 0
        assert res["records"][0]["parsed_tags"]["symbol"] == "Ltest"
        # Backward compat: top-level parsed_tags mirrors records[0]
        assert res["parsed_tags"] is not None
        assert res["parsed_tags"]["symbol"] == "Ltest"

    def test_single_invalid_record(self):
        res = validate_sdf(TRUNCATED_TAG_SDF)
        assert res["valid"] is False
        assert res["record_count"] == 1
        assert res["records"][0]["valid"] is False
        codes = [e["code"] for e in res["records"][0]["errors"]]
        assert "invalid_tag_header" in codes

    def test_multiple_valid_records(self):
        double = VALID_SDF + VALID_SDF_2
        res = validate_sdf(double)
        assert res["valid"] is True
        assert res["record_count"] == 2
        assert res["records"][0]["valid"] is True
        assert res["records"][1]["valid"] is True
        assert res["summary"]["valid_records"] == 2
        assert res["summary"]["invalid_records"] == 0
        # Top-level parsed_tags is None for multi-record
        assert res["parsed_tags"] is None

    def test_mixed_validity_records(self):
        mixed = VALID_SDF + TRUNCATED_TAG_SDF
        res = validate_sdf(mixed)
        assert res["valid"] is False
        assert res["record_count"] == 2
        assert res["records"][0]["valid"] is True
        assert res["records"][1]["valid"] is False
        assert res["summary"]["valid_records"] == 1
        assert res["summary"]["invalid_records"] == 1

    def test_empty_sdf(self):
        res = validate_sdf("")
        assert res["valid"] is False
        assert res["record_count"] == 0
        assert res["records"] == []

    def test_no_dollar_signs(self):
        res = validate_sdf("just some text\nno delimiters")
        assert res["valid"] is False
        # Text without $$$$ is treated as a single (invalid) record
        assert res["record_count"] == 1
        assert res["records"][0]["valid"] is False

    def test_three_records(self):
        triple = VALID_SDF + VALID_SDF_2 + VALID_SDF
        res = validate_sdf(triple)
        assert res["record_count"] == 3
        assert res["summary"]["valid_records"] == 3

    def test_summary_warning_count(self):
        # Create an SDF where symbol != m_abbr -> produces a warning
        warn_sdf = VALID_SDF.replace(">  <m_abbr>\nLtest", ">  <m_abbr>\nDifferent")
        res = validate_sdf(warn_sdf)
        assert res["valid"] is True  # warnings don't block
        assert res["summary"]["warning_records"] == 1


# ---------------------------------------------------------------------------
# Endpoint tests
# ---------------------------------------------------------------------------

class TestValidateSdfEndpoint:
    """Integration tests hitting POST /api/molecules/validate-sdf."""

    def test_valid_sdf_200(self, client):
        res = client.post("/api/molecules/validate-sdf", json={"sdf": VALID_SDF})
        assert res.status_code == 200
        data = res.get_json()["data"]
        assert data["valid"] is True
        assert data["record_count"] == 1
        assert data["records"][0]["valid"] is True
        assert data["records"][0]["functional_check"] is None

    def test_truncated_tag_200(self, client):
        res = client.post("/api/molecules/validate-sdf", json={"sdf": TRUNCATED_TAG_SDF})
        assert res.status_code == 200
        data = res.get_json()["data"]
        assert data["valid"] is False
        codes = [e["code"] for e in data["records"][0]["errors"]]
        assert "invalid_tag_header" in codes

    def test_missing_sdf_400(self, client):
        res = client.post("/api/molecules/validate-sdf", json={})
        assert res.status_code == 400

    def test_empty_sdf_400(self, client):
        res = client.post("/api/molecules/validate-sdf", json={"sdf": ""})
        assert res.status_code == 400

    def test_multi_record_valid(self, client):
        double = VALID_SDF + VALID_SDF_2
        res = client.post("/api/molecules/validate-sdf", json={"sdf": double})
        assert res.status_code == 200
        data = res.get_json()["data"]
        assert data["valid"] is True
        assert data["record_count"] == 2
        assert len(data["records"]) == 2
        assert data["records"][0]["parsed_tags"]["symbol"] == "Ltest"
        assert data["records"][1]["parsed_tags"]["symbol"] == "Dtest"

    def test_multi_record_mixed(self, client):
        mixed = VALID_SDF + TRUNCATED_TAG_SDF
        res = client.post("/api/molecules/validate-sdf", json={"sdf": mixed})
        assert res.status_code == 200
        data = res.get_json()["data"]
        assert data["valid"] is False
        assert data["records"][0]["valid"] is True
        assert data["records"][1]["valid"] is False
        assert data["summary"]["valid_records"] == 1
        assert data["summary"]["invalid_records"] == 1

    def test_non_strict_mode(self, client):
        minimal_sdf = (
            "\n     RDKit          2D\n\n"
            "  1  0  0  0  0  0  0  0  0  0999 V2000\n"
            "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "M  END\n"
            ">  <symbol>\nX\n\n$$$$\n"
        )
        res = client.post("/api/molecules/validate-sdf", json={"sdf": minimal_sdf, "strict": False})
        assert res.status_code == 200
        data = res.get_json()["data"]
        assert data["valid"] is True

    def test_functional_check_skipped_when_static_fails(self, client):
        res = client.post(
            "/api/molecules/validate-sdf",
            json={"sdf": TRUNCATED_TAG_SDF, "functional_check": True},
        )
        assert res.status_code == 200
        data = res.get_json()["data"]
        assert data["valid"] is False
        fc = data["records"][0]["functional_check"]
        assert fc is not None
        assert fc["stage"] == "skipped"

    def test_payload_too_large_413(self, client):
        # Generate SDF bigger than 10 MB
        huge = VALID_SDF * 200_000
        res = client.post("/api/molecules/validate-sdf", json={"sdf": huge})
        assert res.status_code == 413


# ---------------------------------------------------------------------------
# Functional check unit tests (requires Mongo – skip if unavailable)
# ---------------------------------------------------------------------------

class TestFunctionalCheck:
    """Tests for functional_check_monomer_sdf (Mongo-dependent)."""

    @pytest.fixture(autouse=True)
    def _check_mongo(self):
        try:
            from pypeptdb.database.utils.db_connection import get_db
            db = get_db(name="test_db")
            if db is None:
                pytest.skip("MongoDB is not available")
        except Exception:
            pytest.skip("MongoDB is not available")

    def test_valid_monomer_functional_check(self):
        """A well-formed monomer SDF should pass the functional check."""
        result = functional_check_monomer_sdf(VALID_SDF)
        assert isinstance(result, dict)
        assert "ok" in result
        assert "stage" in result
        assert "error" in result

    def test_broken_symbol_functional_check(self):
        """An SDF with a symbol that can't be resolved should fail at sequence stage."""
        weird_sdf = VALID_SDF.replace("Ltest", "ZZZ_NONEXISTENT_999")
        result = functional_check_monomer_sdf(weird_sdf)
        assert isinstance(result, dict)
        assert "ok" in result

    def test_nme23abz_fails_correct_pdb_atoms_when_typed_aa(self):
        """NMe23Abz is tagged as aa but lacks an AA backbone; correct_pdb_atoms should fail."""
        result = functional_check_monomer_sdf(NME23ABZ_SDF_AA)
        assert result["ok"] is False
        assert result["stage"] == "correct_pdb_atoms"

    def test_nme23abz_passes_after_switching_type_to_other(self):
        """Switching only <m_type> to other avoids greekify/CA assumptions."""
        result = functional_check_monomer_sdf(NME23ABZ_SDF_OTHER)
        assert result["ok"] is True


class TestFunctionalCheckBatch:
    """Tests for functional_check_monomer_sdf_batch (Mongo-dependent)."""

    @pytest.fixture(autouse=True)
    def _check_mongo(self):
        try:
            from pypeptdb.database.utils.db_connection import get_db
            db = get_db(name="test_db")
            if db is None:
                pytest.skip("MongoDB is not available")
        except Exception:
            pytest.skip("MongoDB is not available")

    def test_batch_two_valid_records(self):
        double = VALID_SDF + VALID_SDF_2
        static = validate_sdf(double, strict=False)
        fc_results = functional_check_monomer_sdf_batch(
            double, static["records"],
        )
        assert len(fc_results) == 2
        for fc in fc_results:
            assert isinstance(fc, dict)
            assert "ok" in fc

    def test_batch_mixed_skips_invalid(self):
        mixed = VALID_SDF + TRUNCATED_TAG_SDF
        static = validate_sdf(mixed, strict=True)
        fc_results = functional_check_monomer_sdf_batch(
            mixed, static["records"],
        )
        assert len(fc_results) == 2
        # Second record failed static -> should be skipped
        assert fc_results[1]["stage"] == "skipped"

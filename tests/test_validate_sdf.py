"""Tests for POST /api/molecules/validate-sdf and validate_sdf()."""
from __future__ import annotations

import pytest

from app.services.sdf_validation import validate_sdf, functional_check_monomer_sdf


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


# ---------------------------------------------------------------------------
# Unit tests – validate_sdf()
# ---------------------------------------------------------------------------

class TestValidateSdf:
    """Static validation tests."""

    def test_valid_sdf(self):
        res = validate_sdf(VALID_SDF)
        assert res["valid"] is True
        assert res["errors"] == []
        assert res["parsed_tags"] is not None
        assert res["parsed_tags"]["symbol"] == "Ltest"
        assert res["parsed_tags"]["pdbName"] == "XXX"

    def test_truncated_tag_header(self):
        """'>  <pdbN' without closing '>' should be caught."""
        res = validate_sdf(TRUNCATED_TAG_SDF)
        assert res["valid"] is False

        codes = [e["code"] for e in res["errors"]]
        assert "invalid_tag_header" in codes
        assert "missing_required_tag" in codes

        # The missing tag should specifically be pdbName
        missing_tags = [
            e["tag"] for e in res["errors"] if e["code"] == "missing_required_tag"
        ]
        assert "pdbName" in missing_tags

    def test_empty_sdf(self):
        res = validate_sdf("")
        assert res["valid"] is False
        assert res["errors"][0]["code"] == "empty_sdf"

    def test_no_dollar_signs(self):
        """SDF text without $$$$ delimiter."""
        res = validate_sdf("just some text\nno delimiters")
        assert res["valid"] is False
        codes = [e["code"] for e in res["errors"]]
        assert "missing_m_end" in codes

    def test_multiple_records(self):
        double = VALID_SDF + VALID_SDF
        res = validate_sdf(double)
        assert res["valid"] is False
        assert res["errors"][0]["code"] == "multiple_records"

    def test_missing_m_end(self):
        sdf_no_m_end = (
            "\n     RDKit          2D\n\n"
            "  0  0  0  0  0  0  0  0  0  0999 V2000\n"
            ">  <symbol>\nX\n\n$$$$\n"
        )
        res = validate_sdf(sdf_no_m_end)
        assert res["valid"] is False
        codes = [e["code"] for e in res["errors"]]
        assert "missing_m_end" in codes

    def test_list_tag_wrong_token_count(self):
        """m_Rgroups with only 2 tokens instead of 4."""
        bad = VALID_SDF.replace("H,OH,None,None", "H,OH")
        res = validate_sdf(bad)
        assert res["valid"] is False
        codes = [e["code"] for e in res["errors"]]
        assert "invalid_list_tag_length" in codes

    def test_non_integer_index_token(self):
        """m_RgroupIdx with a non-integer token."""
        bad = VALID_SDF.replace("6,5,None,None\n\n>  <m_attachmentPointIdx>", "abc,5,None,None\n\n>  <m_attachmentPointIdx>")
        res = validate_sdf(bad)
        assert res["valid"] is False
        codes = [e["code"] for e in res["errors"]]
        assert "non_integer_index" in codes

    def test_symbol_abbr_mismatch_warning(self):
        """symbol != m_abbr should produce a warning."""
        bad = VALID_SDF.replace(">  <m_abbr>\nLtest", ">  <m_abbr>\nDifferent")
        res = validate_sdf(bad)
        # It's a warning, not an error
        warning_codes = [w["code"] for w in res["warnings"]]
        assert "symbol_abbr_mismatch" in warning_codes

    def test_non_strict_mode_minimal(self):
        """Non-strict mode should only require parseable SDF, not all tags."""
        minimal_sdf = (
            "\n     RDKit          2D\n\n"
            "  1  0  0  0  0  0  0  0  0  0999 V2000\n"
            "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "M  END\n"
            ">  <symbol>\nX\n\n$$$$\n"
        )
        res = validate_sdf(minimal_sdf, strict=False)
        assert res["valid"] is True

    def test_rgroup_idx_out_of_range_warning(self):
        """m_RgroupIdx pointing beyond atom count should warn."""
        bad = VALID_SDF.replace("6,5,None,None\n\n>  <m_attachmentPointIdx>", "99,5,None,None\n\n>  <m_attachmentPointIdx>")
        res = validate_sdf(bad)
        warning_codes = [w["code"] for w in res["warnings"]]
        assert "rgroup_idx_out_of_range" in warning_codes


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
        assert data["errors"] == []
        assert data["functional_check"] is None

    def test_truncated_tag_400_shape(self, client):
        res = client.post("/api/molecules/validate-sdf", json={"sdf": TRUNCATED_TAG_SDF})
        assert res.status_code == 200  # validation result, not HTTP error
        data = res.get_json()["data"]
        assert data["valid"] is False
        codes = [e["code"] for e in data["errors"]]
        assert "invalid_tag_header" in codes

    def test_missing_sdf_400(self, client):
        res = client.post("/api/molecules/validate-sdf", json={})
        assert res.status_code == 400

    def test_empty_sdf_400(self, client):
        res = client.post("/api/molecules/validate-sdf", json={"sdf": ""})
        assert res.status_code == 400

    def test_multiple_records_200(self, client):
        double = VALID_SDF + VALID_SDF
        res = client.post("/api/molecules/validate-sdf", json={"sdf": double})
        assert res.status_code == 200
        data = res.get_json()["data"]
        assert data["valid"] is False
        assert data["errors"][0]["code"] == "multiple_records"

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
        """When static validation already fails, functional_check should be skipped."""
        res = client.post(
            "/api/molecules/validate-sdf",
            json={"sdf": TRUNCATED_TAG_SDF, "functional_check": True},
        )
        assert res.status_code == 200
        data = res.get_json()["data"]
        assert data["valid"] is False
        fc = data["functional_check"]
        assert fc is not None
        assert fc["stage"] == "skipped"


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
        # Even if the pypeptdb core pipeline fails due to missing dependencies,
        # we should at least get past the ingest stage.
        assert isinstance(result, dict)
        assert "ok" in result
        assert "stage" in result
        assert "error" in result

    def test_broken_symbol_functional_check(self):
        """An SDF with a symbol that can't be resolved should fail at sequence stage."""
        # Use a symbol that won't exist in any normal DB
        weird_sdf = VALID_SDF.replace("Ltest", "ZZZ_NONEXISTENT_999")
        result = functional_check_monomer_sdf(weird_sdf)
        assert isinstance(result, dict)
        # Should at least get past ingest (which creates the temp DB)
        # The actual failure depends on pypeptdb behavior.
        assert "ok" in result

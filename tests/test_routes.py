"""
API route endpoint tests.

Tests all Flask endpoints for correct status codes, response structure,
security headers, health/version status, and error handling.
"""

import json
from typing import Any

import pytest

from utils.exceptions import InvalidCompoundError


@pytest.fixture
def offline_pubchem(monkeypatch):
    """Synthetic response fixture for route behavior, not a live API test."""
    from services import pubchem_service

    aspirin_smiles = "CC(=O)OC1=CC=CC=C1C(=O)O"

    def lookup(query):
        if query.strip().lower() != "aspirin":
            raise InvalidCompoundError(query)
        return {
            "name": "Aspirin", "smiles": aspirin_smiles, "cid": 2244,
            "formula": "C9H8O4", "mw": 180.16, "logp": 1.2,
            "tpsa": 63.6, "hbd": 1, "hba": 4, "rot": 3,
        }

    monkeypatch.setattr(pubchem_service, "lookup_compound", lookup)
    monkeypatch.setattr(
        pubchem_service,
        "get_compound_name",
        lambda smiles, mol: "Aspirin" if smiles == aspirin_smiles else "Test compound",
    )


class TestIndexRoute:
    """Tests for GET /"""

    def test_index_returns_html(self, client: Any) -> None:
        """Index route should return 200 with HTML content."""
        resp = client.get("/")
        assert resp.status_code == 200
        assert b"Molevia AI" in resp.data

    def test_index_content_type(self, client: Any) -> None:
        """Index should return text/html content type."""
        resp = client.get("/")
        assert "text/html" in resp.content_type


class TestHealthAndVersionRoutes:
    """Tests for GET /api/v1/health, GET /health, GET /version."""

    def test_health_endpoint(self, client: Any) -> None:
        """Health endpoint should return 200 with healthy status and metadata."""
        for path in ["/api/v1/health", "/api/health"]:
            resp = client.get(path)
            assert resp.status_code == 200
            data = resp.get_json()
            assert data["status"] == "healthy"
            assert "version" in data
            assert "timestamp" in data
            assert "uptime" in data

    def test_version_endpoint(self, client: Any) -> None:
        """Version endpoint should return active version and API prefix."""
        for path in ["/api/v1/version", "/api/version"]:
            resp = client.get(path)
            assert resp.status_code == 200
            data = resp.get_json()
            assert "version" in data
            assert data["api"] == "v1"

    def test_security_headers_present(self, client: Any) -> None:
        """Security headers should be set on API responses."""
        resp = client.get("/api/v1/health")
        assert resp.headers.get("X-Content-Type-Options") == "nosniff"
        assert resp.headers.get("X-Frame-Options") in ("DENY", "SAMEORIGIN")
        assert resp.headers.get("X-XSS-Protection") == "1; mode=block"


class TestOpenApiDocumentation:
    """Tests for Swagger UI and OpenAPI JSON endpoints."""

    def test_docs_swagger_ui_endpoint(self, client: Any) -> None:
        """Swagger UI docs page should return 200."""
        resp = client.get("/docs/")
        assert resp.status_code == 200
        assert b"swagger" in resp.data.lower() or b"flasgger" in resp.data.lower()

    def test_openapi_json_endpoint(self, client: Any) -> None:
        """OpenAPI JSON spec endpoint should return 200 and valid JSON."""
        resp = client.get("/openapi.json")
        assert resp.status_code == 200
        data = resp.get_json()
        assert "swagger" in data or "openapi" in data


@pytest.mark.usefixtures("offline_pubchem")
class TestCompoundRoute:
    """Tests for GET /api/compound and /api/v1/compound"""

    def test_compound_empty_query_returns_400(self, client: Any) -> None:
        """Empty query should return 400."""
        resp = client.get("/api/compound")
        assert resp.status_code == 400
        data = resp.get_json()
        assert "error" in data

    def test_compound_empty_string_query_returns_400(self, client: Any) -> None:
        """Whitespace-only query should return 400."""
        resp = client.get("/api/compound?query=   ")
        assert resp.status_code == 400

    def test_compound_too_long_query_returns_400(self, client: Any) -> None:
        """Query exceeding max length should return 400."""
        long_query = "A" * 1000
        resp = client.get(f"/api/compound?query={long_query}")
        assert resp.status_code == 400
        data = resp.get_json()
        assert "too long" in data["error"]

    def test_compound_route_with_q_param(self, client: Any) -> None:
        """The route should work when querying with 'q' instead of 'query'."""
        resp = client.get("/api/v1/compound?q=aspirin")
        assert resp.status_code == 200
        data = resp.get_json()
        assert data["name"] == "Aspirin"
        assert data["smiles"] == "CC(=O)OC1=CC=CC=C1C(=O)O"


@pytest.mark.usefixtures("offline_pubchem")
class TestAnalyzeRoute:
    """Tests for POST /api/analyze and /api/v1/analyze"""

    def test_analyze_valid_aspirin(self, client: Any) -> None:
        """Analyzing aspirin SMILES should return full descriptor set."""
        resp = client.post(
            "/api/analyze",
            data=json.dumps({"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"}),
            content_type="application/json",
        )
        assert resp.status_code == 200
        data = resp.get_json()

        expected_keys = [
            "name",
            "mw",
            "logp",
            "hbd",
            "hba",
            "tpsa",
            "rot_bonds",
            "qed",
            "rings",
            "aromatic_rings",
            "fsp3",
            "complexity",
            "targets",
            "svg2d",
            "mblock",
        ]
        for key in expected_keys:
            assert key in data, f"Missing key: {key}"

        assert 170 < data["mw"] < 190
        assert 0 < data["logp"] < 3
        assert data["hbd"] >= 0
        assert data["hba"] >= 0
        assert data["qed"] > 0
        assert isinstance(data["targets"], list)
        assert len(data["targets"]) > 0
        assert len(data["svg2d"]) > 100
        assert data["mblock"] is not None

    def test_analyze_valid_caffeine(self, client: Any) -> None:
        """Analyzing caffeine SMILES should return valid descriptors."""
        resp = client.post(
            "/api/analyze",
            data=json.dumps({"smiles": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"}),
            content_type="application/json",
        )
        assert resp.status_code == 200
        data = resp.get_json()
        assert 190 < data["mw"] < 200
        assert data["rings"] >= 2

    def test_analyze_invalid_smiles_returns_400(self, client: Any) -> None:
        """Invalid SMILES string should return 400."""
        resp = client.post(
            "/api/analyze",
            data=json.dumps({"smiles": "NOT_A_SMILES_STRING"}),
            content_type="application/json",
        )
        assert resp.status_code == 400
        data = resp.get_json()
        assert "error" in data

    def test_analyze_empty_smiles_returns_400(self, client: Any) -> None:
        """Empty SMILES should return 400."""
        resp = client.post(
            "/api/analyze",
            data=json.dumps({"smiles": ""}),
            content_type="application/json",
        )
        assert resp.status_code == 400

    def test_analyze_no_body_returns_400(self, client: Any) -> None:
        """Missing request body should return 400."""
        resp = client.post(
            "/api/analyze",
            data=json.dumps({}),
            content_type="application/json",
        )
        assert resp.status_code == 400

    def test_analyze_no_json_content_type_returns_400(self, client: Any) -> None:
        """Request without JSON content type should return 400."""
        resp = client.post("/api/analyze", data="not json")
        assert resp.status_code == 400

    def test_analyze_too_long_smiles_returns_400(self, client: Any) -> None:
        """SMILES exceeding max length should return 400."""
        long_smiles = "C" * 3000
        resp = client.post(
            "/api/analyze",
            data=json.dumps({"smiles": long_smiles}),
            content_type="application/json",
        )
        assert resp.status_code == 400
        data = resp.get_json()
        assert "too long" in data["error"]

    def test_v1_analyze_route_works(self, client: Any) -> None:
        """The /api/v1/ versioned route should also work."""
        resp = client.post(
            "/api/v1/analyze",
            data=json.dumps({"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"}),
            content_type="application/json",
        )
        assert resp.status_code == 200

    def test_name_based_compound_resolution(self, client: Any) -> None:
        """Analyzing a compound name (e.g. aspirin) should resolve and return full descriptors."""
        resp = client.post(
            "/api/analyze",
            data=json.dumps({"smiles": "aspirin"}),
            content_type="application/json",
        )
        assert resp.status_code == 200
        data = resp.get_json()
        assert data["name"] == "Aspirin"
        assert data["smiles"] == "CC(=O)OC1=CC=CC=C1C(=O)O"
        assert "descriptors" in data

    def test_smiles_based_compound_resolution(self, client: Any) -> None:
        """Analyzing a valid SMILES string should return descriptors directly."""
        resp = client.post(
            "/api/analyze",
            data=json.dumps({"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"}),
            content_type="application/json",
        )
        assert resp.status_code == 200
        data = resp.get_json()
        assert data["smiles"] == "CC(=O)OC1=CC=CC=C1C(=O)O"

    def test_invalid_compound_input(self, client: Any) -> None:
        """Analyzing an invalid compound input should return readable 400 error."""
        resp = client.post(
            "/api/analyze",
            data=json.dumps({"smiles": "asdfgh123"}),
            content_type="application/json",
        )
        assert resp.status_code == 400
        data = resp.get_json()
        assert "Could not resolve compound input" in data["error"]


class TestSdfRoute:
    """Tests for GET /api/sdf and /api/v1/sdf"""

    def test_sdf_empty_cid_returns_400(self, client: Any) -> None:
        """Empty CID should return 400."""
        resp = client.get("/api/sdf")
        assert resp.status_code == 400
        data = resp.get_json()
        assert "error" in data

    def test_sdf_non_numeric_cid_returns_400(self, client: Any) -> None:
        """Non-numeric CID should return 400."""
        resp = client.get("/api/sdf?cid=abc")
        assert resp.status_code == 400
        data = resp.get_json()
        assert "numeric" in data["error"]

    def test_sdf_whitespace_cid_returns_400(self, client: Any) -> None:
        """Whitespace-only CID should return 400."""
        resp = client.get("/api/sdf?cid=   ")
        assert resp.status_code == 400

    def test_v1_sdf_route_works(self, client: Any) -> None:
        """The /api/v1/ versioned route should also work."""
        resp = client.get("/api/v1/sdf")
        assert resp.status_code == 400


class TestIntelligenceRoutes:
    """Tests for POST /api/v1/intelligence/score and /api/v1/intelligence/prioritize"""

    def test_intelligence_score_aspirin(self, client: Any) -> None:
        payload = {
            "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
            "name": "Aspirin",
            "target": "COX2",
        }
        resp = client.post(
            "/api/v1/intelligence/score",
            data=json.dumps(payload),
            content_type="application/json",
        )
        assert resp.status_code == 200
        data = resp.get_json()
        assert "score" in data
        assert "confidence" in data
        assert "priority" in data
        assert "components" in data
        assert data["version"] == "MIIS-1.0"
        assert 0.0 <= data["score"] <= 100.0
        assert 0.0 <= data["confidence"] <= 1.0

    def test_intelligence_prioritize_batch(self, client: Any) -> None:
        payload = {
            "target": "EGFR",
            "candidates": [
                {
                    "name": "Candidate A",
                    "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
                    "analysis_results": {
                        "affinity": {"prediction": {"affinity_score": 9.1, "binding_probability": 0.92}},
                        "docking": {"docking": {"binding_energy": -9.8}},
                        "admet": {"predictions": {"ames": {"prediction": "Non-mutagenic"}, "herg": {"prediction": "Low risk"}}},
                        "descriptors": {"mw": 180.0, "logp": 1.2, "qed": 0.8},
                    },
                },
                {
                    "name": "Candidate B",
                    "smiles": "C1=CC=CC=C1",
                    "analysis_results": {
                        "affinity": {"prediction": {"affinity_score": 4.1, "binding_probability": 0.15}},
                        "docking": {"docking": {"binding_energy": -4.2}},
                        "admet": {"predictions": {"ames": {"prediction": "Mutagenic"}, "herg": {"prediction": "High risk"}}},
                        "descriptors": {"mw": 78.0, "logp": 2.1, "qed": 0.4},
                    },
                },
            ],
        }
        resp = client.post(
            "/api/v1/intelligence/prioritize",
            data=json.dumps(payload),
            content_type="application/json",
        )
        assert resp.status_code == 200
        data = resp.get_json()
        assert data["total_candidates"] == 2
        assert len(data["prioritized_candidates"]) == 2
        assert data["prioritized_candidates"][0]["rank"] == 1
        assert data["prioritized_candidates"][0]["compound_name"] == "Candidate A"
        assert data["top_candidate"]["compound_name"] == "Candidate A"

    def test_intelligence_score_v1_1_endpoint(self, client: Any) -> None:
        payload = {
            "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
            "target": "EGFR",
            "scoring_version": "MIIS-1.1",
        }
        resp = client.post(
            "/api/v1/intelligence/score",
            data=json.dumps(payload),
            content_type="application/json",
        )
        assert resp.status_code == 200
        data = resp.get_json()
        assert data["version"] == "MIIS-1.1"
        assert data["target_class"] == "KINASE"
        assert "engagement_gate_passed" in data
        assert "engagement_score" in data
        assert "quality_score" in data

    def test_intelligence_score_v1_2_endpoint(self, client: Any) -> None:
        payload = {
            "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
            "target": "EGFR",
            "scoring_version": "MIIS-1.2",
        }
        resp = client.post(
            "/api/v1/intelligence/score",
            data=json.dumps(payload),
            content_type="application/json",
        )
        assert resp.status_code == 200
        data = resp.get_json()
        assert data["version"] == "MIIS-1.2"
        assert "msi_result" in data
        assert "applicability_domain" in data
        assert "cross_modal_agreement" in data

    def test_specificity_analyze_route(self, client: Any) -> None:
        payload = {
            "smiles": "CC(=O)Oc1ccccc1C(=O)O",
            "target": "EGFR",
            "compound_name": "Aspirin",
        }
        resp = client.post(
            "/api/v1/specificity/analyze",
            data=json.dumps(payload),
            content_type="application/json",
        )
        assert resp.status_code == 200
        data = resp.get_json()
        assert "msi" in data
        assert "target_evaluation" in data
        assert "unrelated_evaluations" in data
        assert "provenance" in data

    def test_evidence_evaluate_route(self, client: Any) -> None:
        payload = {
            "smiles": "CC(=O)Oc1ccccc1C(=O)O",
            "target": "EGFR",
            "affinity_data": {"prediction": {"affinity_score": 7.0}},
            "docking_data": {"docking": {"binding_affinity": -6.5}},
        }
        resp = client.post(
            "/api/v1/evidence/evaluate",
            data=json.dumps(payload),
            content_type="application/json",
        )
        assert resp.status_code == 200
        data = resp.get_json()
        assert "applicability_domain" in data
        assert "cross_modal_agreement" in data
        assert "evidence_records" in data
        assert "overall_reliability" in data



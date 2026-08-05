"""
Tests for Version 3.3 — Multi-Target Virtual Screening & Target Ranking.

Covers:
- 50-target protein database expansion & UniProt metadata lookup
- Virtual screening engine (screen_compound, parallel thread pool execution)
- Target ranking and sorting algorithms
- Polypharmacology scientific explanation generator
- CSV export utility (export_screening_csv)
- API endpoint POST /api/v1/screen-targets & /api/screen-targets
- Caching behavior (screen:{smiles}) and error handling
"""

from typing import Any

from ai.target_database import get_target_info, list_known_targets
from ai.virtual_screening import (
    generate_polypharmacology_summary,
    screen_compound,
)
from schemas.virtual_screening import VirtualScreeningResponse
from utils.export import export_screening_csv


class TestTargetDatabaseExpansion:
    """Tests for 50-target protein database registry."""

    def test_database_contains_50_targets(self) -> None:
        """Database should contain 50 curated target protein sequences."""
        targets = list_known_targets()
        assert len(targets) == 50
        symbols = [t["symbol"] for t in targets]
        assert "EGFR" in symbols
        assert "HER2" in symbols
        assert "COX1" in symbols
        assert "COX2" in symbols
        assert "DRD2" in symbols
        assert "BTK" in symbols

    def test_target_metadata_fields(self) -> None:
        """Each target should contain full name, UniProt ID, family, and disease relevance."""
        info = get_target_info("EGFR")
        assert info is not None
        assert info["symbol"] == "EGFR"
        assert info["uniprot_id"] == "P00533"
        assert "Receptor Tyrosine Kinase" in info["family"]
        assert "Oncology" in info["disease"]

    def test_uniprot_lookup(self) -> None:
        """UniProt ID lookup in target database."""
        info = get_target_info("P23219")  # COX1
        assert info is not None
        assert info["symbol"] == "COX1"


class TestVirtualScreeningEngine:
    """Tests for multi-target virtual screening and ranking."""

    def test_screen_compound_aspirin(self) -> None:
        """screen_compound should evaluate target panel and return top 10 ranked targets."""
        res = screen_compound("CC(=O)OC1=CC=CC=C1C(=O)O", top_n=10)
        assert "compound" in res
        assert res["total_targets_screened"] == 50
        assert len(res["top_targets"]) == 10
        assert "summary" in res

        # Verify ranking order (descending by probability & affinity)
        top = res["top_targets"]
        for i in range(len(top) - 1):
            assert top[i]["probability"] >= top[i + 1]["probability"]

    def test_screen_compound_with_target_filter(self) -> None:
        """Filtering screening by target_symbols."""
        res = screen_compound("CC(=O)OC1=CC=CC=C1C(=O)O", target_symbols=["COX1", "COX2", "EGFR"])
        assert res["total_targets_screened"] == 3
        symbols = [t["symbol"] for t in res["top_targets"]]
        assert "COX1" in symbols
        assert "COX2" in symbols

    def test_polypharmacology_summary_generation(self) -> None:
        """generate_polypharmacology_summary synthesizes target profile into factual sentences."""
        compound_info = {"smiles": "CC(=O)O"}
        top_targets = [
            {
                "symbol": "COX1",
                "full_name": "Prostaglandin G/H synthase 1",
                "probability": 0.94,
                "affinity": 8.7,
                "classification": "Strong Binder",
                "family": "Cyclooxygenase Enzyme",
            },
            {
                "symbol": "COX2",
                "full_name": "Prostaglandin G/H synthase 2",
                "probability": 0.91,
                "affinity": 8.5,
                "classification": "Strong Binder",
                "family": "Cyclooxygenase Enzyme",
            },
        ]
        summary = generate_polypharmacology_summary(compound_info, top_targets, 50)
        assert "COX1" in summary
        assert "primary predicted biological target" in summary
        assert "polypharmacology" in summary


class TestExportCSV:
    """Tests for CSV screening exporter."""

    def test_export_screening_csv(self) -> None:
        """export_screening_csv converts top target list to valid CSV string."""
        targets = [
            {
                "symbol": "EGFR",
                "full_name": "Epidermal growth factor receptor",
                "uniprot_id": "P00533",
                "family": "Receptor Tyrosine Kinase",
                "affinity": 8.7,
                "probability": 0.94,
                "classification": "Strong Binder",
                "confidence": 0.92,
            }
        ]
        csv_str = export_screening_csv(targets)
        assert "Rank,Symbol,Full Name,UniProt ID" in csv_str
        assert "1,EGFR,Epidermal growth factor receptor,P00533" in csv_str


class TestVirtualScreeningAPIEndpoint:
    """Tests for POST /api/v1/screen-targets API endpoint."""

    def test_valid_screening_request_json(self, client: Any) -> None:
        """POST /api/v1/screen-targets should return 200 with JSON payload."""
        payload = {"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O", "top_n": 5}
        response = client.post("/api/v1/screen-targets", json=payload)
        assert response.status_code == 200

        data = response.get_json()
        assert data["total_targets_screened"] == 50
        assert len(data["top_targets"]) == 5
        assert "summary" in data

    def test_valid_screening_request_csv_export(self, client: Any) -> None:
        """POST /api/v1/screen-targets with export_format='csv' should return CSV file response."""
        payload = {"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O", "export_format": "csv"}
        response = client.post("/api/v1/screen-targets", json=payload)
        assert response.status_code == 200
        assert "text/csv" in response.content_type
        assert "Rank,Symbol,Full Name" in response.get_data(as_text=True)

    def test_backward_compatible_screen_endpoint(self, client: Any) -> None:
        """POST /api/screen-targets should also succeed."""
        payload = {"smiles": "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O"}  # Ibuprofen
        response = client.post("/api/screen-targets", json=payload)
        assert response.status_code == 200

    def test_invalid_smiles_rejected(self, client: Any) -> None:
        """Invalid SMILES string should return HTTP 400."""
        payload = {"smiles": "INVALID_SMILES_STRING"}
        response = client.post("/api/v1/screen-targets", json=payload)
        assert response.status_code == 400

    def test_caching_behavior(self, client: Any) -> None:
        """Repeated virtual screening request should return cached response."""
        payload = {"smiles": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"}  # Caffeine
        res1 = client.post("/api/v1/screen-targets", json=payload)
        assert res1.status_code == 200

        res2 = client.post("/api/v1/screen-targets", json=payload)
        assert res2.status_code == 200
        assert res1.get_json() == res2.get_json()

    def test_response_schema_dataclass(self) -> None:
        """VirtualScreeningResponse schema dataclass to_dict conversion."""
        resp = VirtualScreeningResponse(
            compound={"smiles": "CC(=O)O"},
            total_targets_screened=50,
            top_targets=[{"symbol": "EGFR"}],
            summary="Test screening summary",
        )
        d = resp.to_dict()
        assert d["total_targets_screened"] == 50
        assert d["top_targets"][0]["symbol"] == "EGFR"

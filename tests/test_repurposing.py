from tests.helpers import authenticated_test_client
"""
Unit tests for Drug Repurposing Engine, Databases, Ranking, Evidence, Export, and API Endpoints.
"""

from typing import Any, Generator

import pytest

from ai.disease_database import get_disease_db
from ai.drug_database import get_drug_db
from ai.evidence import EvidenceEngine
from ai.graph_builder import get_global_knowledge_graph
from ai.graph_ranking import rank_candidate_diseases
from ai.pathways import get_pathway_db
from ai.repurposing import repurpose_drug
from app import create_app
from services import graph_service
from utils.export import export_cytoscape_json, export_graphml, export_repurposing_csv


class TestBiomedicalDatabases:
    """Tests for DrugDatabase, DiseaseDatabase, and PathwayDatabase."""

    def test_drug_database_lookup(self) -> None:
        db = get_drug_db()
        aspirin = db.get_drug("Aspirin")
        assert aspirin is not None
        assert aspirin.name == "Aspirin"
        assert "COX1" in aspirin.targets

        # Test lookup by synonym & smiles
        syn_lookup = db.get_drug("acetylsalicylic acid")
        assert syn_lookup == aspirin

        smiles_lookup = db.get_drug("CC(=O)OC1=CC=CC=C1C(=O)O")
        assert smiles_lookup == aspirin

        assert db.get_drug("NONEXISTENT") is None
        assert len(db.list_drugs()) > 5
        assert len(db.to_dict()) > 5

    def test_disease_database_lookup(self) -> None:
        db = get_disease_db()
        dis = db.get_disease("Colorectal Cancer")
        assert dis is not None
        assert dis.ontology_id == "MONDO:0005570"

        # Lookup by ontology ID
        ont_lookup = db.get_disease("MONDO:0005570")
        assert ont_lookup == dis

        assert db.get_disease("NONEXISTENT") is None
        assert len(db.list_diseases()) > 5
        assert len(db.to_dict()) > 5

    def test_pathway_database_lookup(self) -> None:
        db = get_pathway_db()
        pw = db.get_pathway("MAPK Signaling")
        assert pw is not None
        assert pw.pathway_id == "PW:0000008"

        id_lookup = db.get_pathway("PW:0000008")
        assert id_lookup == pw

        assert db.get_pathway("NONEXISTENT") is None
        assert len(db.list_pathways()) > 5
        assert len(db.to_dict()) > 5


class TestRepurposingAndRanking:
    """Tests for ranking ensemble, evidence engine, and repurposing orchestration."""

    def test_graph_ranking_ensemble(self) -> None:
        graph = get_global_knowledge_graph()
        rankings = rank_candidate_diseases("DRUG:Aspirin", graph, top_n=5)
        assert len(rankings) > 0
        top = rankings[0]
        assert "name" in top
        assert "confidence" in top
        assert "evidence_score" in top
        assert top["confidence"] > 0.0
        assert any(d["name"] in ["Colorectal Cancer", "Rheumatoid Arthritis"] for d in rankings)

    def test_evidence_generation(self) -> None:
        engine = EvidenceEngine()
        candidates = [
            {
                "name": "Colorectal Cancer",
                "confidence": 0.89,
                "evidence_score": 0.91,
                "targets": ["COX1", "COX2"],
                "pathways": ["Inflammation"],
            }
        ]
        summary = engine.generate_repurposing_summary(
            "Aspirin", "Irreversible COX-1 and COX-2 enzyme inhibitor.", candidates
        )
        assert "Aspirin" in summary
        assert "Colorectal Cancer" in summary
        assert "COX1" in summary

        # Test empty candidates fallback
        assert "No candidate disease" in engine.generate_repurposing_summary("DrugX", "", [])

    def test_repurpose_drug_orchestration_known_drug(self) -> None:
        res = repurpose_drug("Aspirin", top_n=3)
        assert res["drug"]["name"] == "Aspirin"
        assert len(res["candidate_diseases"]) > 0
        assert "summary" in res

    def test_repurpose_drug_orchestration_unknown_smiles(self) -> None:
        # Aspirin SMILES
        res = repurpose_drug("CC(=O)OC1=CC=CC=C1C(=O)O", top_n=3)
        assert "candidate_diseases" in res
        assert len(res["candidate_diseases"]) > 0


class TestExportFunctions:
    """Tests for CSV, GraphML, and Cytoscape export functions."""

    def test_export_repurposing_csv(self) -> None:
        res = repurpose_drug("Aspirin", top_n=3)
        csv_str = export_repurposing_csv(res)
        assert "Query Drug" in csv_str
        assert "Aspirin" in csv_str
        assert "Colorectal Cancer" in csv_str

    def test_export_graphml(self) -> None:
        graph = get_global_knowledge_graph()
        xml_str = export_graphml(graph)
        assert "<graphml" in xml_str
        assert '<node id="DRUG:Aspirin"' in xml_str

    def test_export_cytoscape_json(self) -> None:
        cy_data = graph_service.get_drug_network_graph("Aspirin", depth=1)
        json_str = export_cytoscape_json(cy_data)
        assert "elements" in json_str
        assert "nodes" in json_str


class TestDrugRepurposingAPIEndpoints:
    """Tests for Flask API endpoints."""

    @pytest.fixture
    def client(self) -> Generator[Any, None, None]:
        app = create_app()
        app.config["TESTING"] = True
        with authenticated_test_client(app) as client:
            yield client

    def test_repurpose_drug_endpoint_json(self, client: Any) -> None:
        response = client.post("/api/v1/repurpose-drug", json={"drug": "Aspirin", "top_n": 5})
        assert response.status_code == 200
        data = response.get_json()
        assert data["drug"]["name"] == "Aspirin"
        assert len(data["candidate_diseases"]) > 0

    def test_repurpose_drug_endpoint_csv_export(self, client: Any) -> None:
        response = client.post("/api/v1/repurpose-drug", json={"drug": "Aspirin", "format": "csv"})
        assert response.status_code == 200
        assert "text/csv" in response.headers["Content-Type"]
        assert "Query Drug" in response.get_data(as_text=True)

    def test_repurpose_drug_endpoint_graphml_export(self, client: Any) -> None:
        response = client.post(
            "/api/v1/repurpose-drug", json={"drug": "Aspirin", "format": "graphml"}
        )
        assert response.status_code == 200
        assert "application/xml" in response.headers["Content-Type"]
        assert "<graphml" in response.get_data(as_text=True)

    def test_repurpose_drug_invalid_payload(self, client: Any) -> None:
        response = client.post("/api/v1/repurpose-drug", json={})
        assert response.status_code == 400
        data = response.get_json()
        assert "error" in data

    def test_drug_network_endpoint(self, client: Any) -> None:
        response = client.get("/api/v1/drug-network/Aspirin?depth=2")
        assert response.status_code == 200
        data = response.get_json()
        assert "elements" in data
        assert len(data["elements"]["nodes"]) > 0

    def test_disease_network_endpoint(self, client: Any) -> None:
        response = client.get("/api/v1/disease-network/Colorectal%20Cancer?depth=2")
        assert response.status_code == 200
        data = response.get_json()
        assert "elements" in data
        assert len(data["elements"]["nodes"]) > 0

    def test_graph_statistics_endpoint(self, client: Any) -> None:
        response = client.get("/api/v1/graph-statistics")
        assert response.status_code == 200
        data = response.get_json()
        assert data["nodes"] > 10
        assert data["edges"] > 10
        assert "connected_components" in data
        assert "average_degree" in data
        assert "density" in data

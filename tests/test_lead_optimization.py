from tests.helpers import authenticated_test_client
"""
Comprehensive Test Suite for Version 3.7 - Lead Optimization & SAR Intelligence.
"""

from typing import Any

import pytest

from app import create_app
from config import TestingConfig


@pytest.fixture
def app() -> Any:
    app = create_app(TestingConfig)
    return app


@pytest.fixture
def client(app: Any) -> Any:
    return authenticated_test_client(app)


# ── AI Module Unit Tests ──────────────────────────────────────────────────────


def test_sar_analysis() -> None:

    from ai.sar import analyze_sar

    res = analyze_sar("CC(=O)OC1=CC=CC=C1C(=O)O", target_symbol="EGFR")
    assert "query_smiles" in res
    assert "activity_cliffs" in res
    assert "sar_trends" in res
    assert "optimization_vectors" in res
    assert isinstance(res["activity_cliffs"], list)


def test_matched_pairs() -> None:
    from ai.matched_pairs import analyze_matched_pairs

    res = analyze_matched_pairs("CC(=O)OC1=CC=CC=C1C(=O)O")
    assert isinstance(res, list)
    if res:
        assert "modified_smiles" in res[0]
        assert "transformation_name" in res[0]
        assert "similarity_score" in res[0]


def test_scaffold_analysis() -> None:
    from ai.scaffold import analyze_scaffold

    res = analyze_scaffold("CC(=O)OC1=CC=CC=C1C(=O)O")
    assert "murcko_scaffold" in res
    assert "generic_scaffold" in res
    assert res["murcko_scaffold"]["scaffold_smiles"] == "c1ccccc1"


def test_bioisosteres() -> None:
    from ai.bioisosteres import suggest_bioisosteres

    res = suggest_bioisosteres("CC(=O)OC1=CC=CC=C1C(=O)O")
    assert "detected_groups" in res
    assert "suggestions" in res
    assert len(res["suggestions"]) > 0


def test_physchem_optimizer() -> None:
    from ai.physchem_optimizer import generate_medchem_recommendations

    recs = generate_medchem_recommendations("CC(=O)OC1=CC=CC=C1C(=O)O")
    assert isinstance(recs, list)
    assert len(recs) > 0
    assert "recommendation" in recs[0]


def test_multi_objective_optimizer() -> None:
    from ai.optimization import MultiObjectiveOptimizer

    opt = MultiObjectiveOptimizer()
    score = opt.score_candidate(
        smiles="CC(=O)OC1=CC=CC=C1C(=O)O",
        transformation_name="Baseline",
        components={"binding_affinity": 0.8, "admet_score": 0.7},
    )
    assert score.total_score > 0.0
    assert score.classification in ("Excellent", "Good", "Acceptable", "Poor")


def test_lead_optimizer() -> None:
    from ai.lead_optimization import optimize_lead

    res = optimize_lead("CC(=O)OC1=CC=CC=C1C(=O)O", target_symbol="EGFR", top_n=5)
    assert "baseline" in res
    assert "candidates" in res
    assert "recommendations" in res
    assert len(res["candidates"]) <= 5


# ── Endpoint Integration Tests ───────────────────────────────────────────────


def test_analyze_sar_endpoint(client: Any) -> None:
    resp = client.post(
        "/api/v1/analyze-sar",
        json={"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O", "target_symbol": "EGFR"},
    )
    assert resp.status_code == 200
    data = resp.get_json()
    assert "activity_cliffs" in data
    assert "sar_trends" in data


def test_optimize_lead_endpoint(client: Any) -> None:
    resp = client.post(
        "/api/v1/optimize-lead",
        json={"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O", "target_symbol": "EGFR", "top_n": 3},
    )
    assert resp.status_code == 200
    data = resp.get_json()
    assert "baseline" in data
    assert "candidates" in data


def test_suggest_bioisosteres_endpoint(client: Any) -> None:
    resp = client.post(
        "/api/v1/suggest-bioisosteres",
        json={"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"},
    )
    assert resp.status_code == 200
    data = resp.get_json()
    assert "suggestions" in data


def test_scaffold_endpoint(client: Any) -> None:
    resp = client.get("/api/v1/scaffold/Aspirin")
    assert resp.status_code == 200
    data = resp.get_json()
    assert data["murcko_scaffold"]["scaffold_smiles"] == "c1ccccc1"


# ── Export Tests ─────────────────────────────────────────────────────────────


def test_export_sar_report() -> None:
    from ai.sar import analyze_sar
    from utils.export import export_sar_report

    res = analyze_sar("CC(=O)OC1=CC=CC=C1C(=O)O")
    report = export_sar_report(res)
    assert "# Structure–Activity Relationship" in report


def test_export_optimization_csv() -> None:
    from ai.lead_optimization import optimize_lead
    from utils.export import export_optimization_csv

    res = optimize_lead("CC(=O)OC1=CC=CC=C1C(=O)O")
    csv_text = export_optimization_csv(res)
    assert "Rank,SMILES,Transformation" in csv_text

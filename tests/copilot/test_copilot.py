from tests.helpers import authenticated_test_client
"""
Comprehensive Test Suite for Version 4.5 - AI Drug Discovery Copilot.
"""

from typing import Any, Dict

import pytest

from app import create_app
from config import TestingConfig
from copilot.explanation_engine import ExplanationEngine
from copilot.orchestrator import CopilotOrchestrator
from copilot.reasoning import ResearchAssistantReasoning
from copilot.recommendation_engine import RecommendationEngine
from copilot.task_manager import TaskManager
from copilot.workflow_engine import WorkflowState, WorkflowTracker


@pytest.fixture
def app() -> Any:
    return create_app(TestingConfig)


@pytest.fixture
def client(app: Any) -> Any:
    return authenticated_test_client(app)


def test_workflow_tracker() -> None:
    tracker = WorkflowTracker("wf_test1", "Aspirin")
    assert tracker.state == WorkflowState.QUEUED
    tracker.update_step("Executing Docking", 50)
    assert tracker.state == WorkflowState.RUNNING
    assert tracker.progress_percent == 50
    tracker.mark_completed()
    assert tracker.state == WorkflowState.COMPLETED
    assert tracker.progress_percent == 100


def test_task_manager() -> None:
    tm = TaskManager()
    tracker = WorkflowTracker("wf_test2", "Ibuprofen")
    tm.register_task(tracker)
    status = tm.get_status("wf_test2")
    assert status is not None and status["status"] == "Queued"

    tm.store_result("wf_test2", {"output": "ok"})
    assert tm.get_result("wf_test2") == {"output": "ok"}
    assert len(tm.list_history()) == 1


def test_recommendation_engine() -> None:

    descriptors = {"mw": 450, "logp": 4.2}
    druglikeness = {"qed": 0.45}
    admet = {
        "predictions": {
            "solubility": {"logs": -3.2},
            "bbb": {"prediction": "BBB-"},
            "ames": {"prediction": "Toxic"},
        }
    }
    docking = {"docking": {"best_pose": {"binding_energy_kcal": -8.5}}}
    affinity = {"prediction": {"affinity_pkd": 8.1}}
    screening = {
        "top_targets": [
            {"symbol": "EGFR", "affinity": 8.5},
            {"symbol": "HER2", "affinity": 8.1},
            {"symbol": "VEGFR2", "affinity": 7.8},
        ]
    }
    lead_opt: Dict[str, Any] = {}

    recs = RecommendationEngine.generate_recommendations(
        descriptors, druglikeness, admet, docking, affinity, screening, lead_opt
    )
    assert isinstance(recs, list)
    assert len(recs) >= 3


def test_explanation_engine() -> None:
    explanations = ExplanationEngine.generate_explanations(
        descriptors={"mw": 180, "logp": 1.2},
        druglikeness={"qed": 0.8},
        admet={"predictions": {"solubility": {"logs": -2.0}, "bbb": {"prediction": "BBB+"}}},
        affinity={},
        docking={"docking": {"best_pose": {"binding_energy_kcal": -7.2}}},
        kg_stats={"total_nodes": 384},
        repurposing={"candidate_diseases": [{"name": "Colorectal Cancer"}]},
    )
    assert len(explanations) == 5
    assert "Module" in explanations[0]["module"]


def test_research_assistant_reasoning() -> None:
    context = {
        "virtual_screening": {
            "top_targets": [
                {
                    "symbol": "EGFR",
                    "full_name": "Epidermal Growth Factor Receptor",
                    "affinity": 8.5,
                    "probability": 0.92,
                }
            ]
        },
        "admet": {"predictions": {"bbb": {"prediction": "BBB-"}}},
        "descriptors": {"mw": 350, "tpsa": 85, "hbd": 2, "logp": 2.1},
        "docking": {"docking": {"best_pose": {"binding_energy_kcal": -8.2}, "engine": "vina"}},
        "repurposing": {
            "candidate_diseases": [{"name": "Oncology Indication", "evidence_score": 0.88}]
        },
    }

    res1 = ResearchAssistantReasoning.answer_question("What is the best predicted target?", context)
    assert "EGFR" in res1["answer"]

    res2 = ResearchAssistantReasoning.answer_question("Why is BBB low?", context)
    assert "BBB-" in res2["answer"]

    res3 = ResearchAssistantReasoning.answer_question(
        "What are the strongest docking interactions?", context
    )
    assert "-8.2" in res3["answer"]


def test_copilot_orchestrator() -> None:
    orchestrator = CopilotOrchestrator()
    res = orchestrator.run_master_workflow("CC(=O)OC1=CC=CC=C1C(=O)O", target_symbol="EGFR")
    assert res["status"] == "Completed"
    assert "descriptors" in res
    assert "admet" in res
    assert "docking" in res
    assert "recommendations" in res
    assert "unified_report" in res


def test_copilot_service_and_api(client: Any, monkeypatch) -> None:
    # Exercise the real workflow with a deterministic boundary response.
    from services import pubchem_service

    def resolve_aspirin(query):
        assert query.lower() == "aspirin"
        return {"name": "Aspirin", "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O", "cid": 2244}

    monkeypatch.setattr(pubchem_service, "lookup_compound", resolve_aspirin)
    # Synchronous API run
    resp1 = client.post(
        "/api/v1/copilot/run", json={"smiles_or_name": "Aspirin", "async_mode": False}
    )
    assert resp1.status_code == 200
    data1 = resp1.get_json()
    assert data1["status"] == "Completed"
    wid = data1["workflow_id"]

    # Status route
    resp2 = client.get(f"/api/v1/copilot/status/{wid}")
    assert resp2.status_code == 200
    assert resp2.get_json()["status"] == "Completed"

    # History route
    resp3 = client.get("/api/v1/copilot/history")
    assert resp3.status_code == 200
    assert resp3.get_json()["total"] >= 1

    # Assistant route
    resp4 = client.post(
        "/api/v1/copilot/assistant",
        json={"question": "What is the best predicted target?", "context_results": data1},
    )
    assert resp4.status_code == 200
    assert "answer" in resp4.get_json()

    assert "answer" in resp4.get_json()

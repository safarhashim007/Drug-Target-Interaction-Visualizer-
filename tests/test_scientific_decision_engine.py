from tests.helpers import authenticated_test_client
"""
Unit and integration tests for Molevia Intelligence Layer v1 — Explainable Scientific Decision Engine.

Validates that computational outputs are converted into rigorous, explainable research decisions:
- ADVANCE_TO_IN_VITRO
- OPTIMIZE_PHARMACOKINETICS
- STRUCTURAL_MODIFICATION_REQUIRED
- COUNTER_SCREEN_SELECTIVITY
- DEPENALIZE_AND_DISCARD
"""

import pytest
from flask.testing import FlaskClient

from app import create_app
from intelligence.decision_engine import (
    DecisionAction,
    DecisionStatus,
    ScientificDecision,
    generate_scientific_decision,
)
from intelligence.models import ComponentScore, PenaltyDeduction
from intelligence.scoring import calculate_miis


@pytest.fixture
def client():
    app = create_app()
    app.config["TESTING"] = True
    with authenticated_test_client(app) as client:
        yield client


def test_advance_to_in_vitro_lead():
    """Verify that a high-potency, safe compound receives ADVANCE_TO_IN_VITRO recommendation."""
    components = {
        "binding_affinity": ComponentScore("Binding Affinity", {"pkd": 8.5}, 90.0, 0.30, 27.0, "Optimal"),
        "docking_quality": ComponentScore("Docking Quality", {"binding_energy_kcal_mol": -9.2, "h_bonds_count": 3}, 85.0, 0.25, 21.25, "Optimal"),
        "admet_safety": ComponentScore("ADMET Safety", {"ames_mutagenicity": "Negative", "herg_cardiotoxicity": "Low", "logs_solubility": -3.2}, 85.0, 0.20, 17.0, "Optimal"),
        "drug_likeness": ComponentScore("Drug-likeness", {"mw": 380.0, "qed": 0.82, "lipinski_violations": 0}, 90.0, 0.15, 13.5, "Optimal"),
        "target_confidence": ComponentScore("Target Confidence", {}, 80.0, 0.10, 8.0, "Optimal"),
    }
    decision = generate_scientific_decision(
        score=86.75,
        confidence=0.88,
        components=components,
        penalties=[],
        target_symbol="EGFR",
        target_class="KINASE",
        engagement_gate_passed=True,
        engagement_score=87.5,
        quality_score=85.0,
        compound_name="Erlotinib Lead",
    )

    assert isinstance(decision, ScientificDecision)
    assert decision.action == DecisionAction.HIGH_PRIORITY_HYPOTHESIS_REVIEW
    assert decision.status == DecisionStatus.RECOMMENDED
    assert decision.action_label == "High-Priority Hypothesis Review"
    assert "Erlotinib Lead" in decision.executive_summary
    assert len(decision.key_strengths) >= 2
    assert len(decision.actionable_recommendations) >= 3
    assert any("experimental data" in r.lower() for r in decision.actionable_recommendations)


def test_optimize_pharmacokinetics_due_to_liabilities():
    """Verify that a potent binder with ADMET liabilities (hERG / Ames) triggers OPTIMIZE_PHARMACOKINETICS."""
    components = {
        "binding_affinity": ComponentScore("Binding Affinity", {"pkd": 8.0}, 85.0, 0.30, 25.5, "Optimal"),
        "docking_quality": ComponentScore("Docking Quality", {"binding_energy_kcal_mol": -8.5, "h_bonds_count": 2}, 78.0, 0.25, 19.5, "Favorable"),
        "admet_safety": ComponentScore("ADMET Safety", {"ames_mutagenicity": "Mutagenic Alert", "herg_cardiotoxicity": "High Risk", "logs_solubility": -6.2}, 35.0, 0.20, 7.0, "High Risk"),
        "drug_likeness": ComponentScore("Drug-likeness", {"mw": 450.0, "qed": 0.60, "lipinski_violations": 0}, 75.0, 0.15, 11.25, "Favorable"),
        "target_confidence": ComponentScore("Target Confidence", {}, 70.0, 0.10, 7.0, "Moderate"),
    }
    penalties = [
        PenaltyDeduction("Genotoxicity", "Positive Ames mutagenicity alert", 20.0, "Critical"),
        PenaltyDeduction("Cardiotoxicity", "High hERG cardiotoxicity risk", 20.0, "Critical"),
    ]
    decision = generate_scientific_decision(
        score=58.0,
        confidence=0.82,
        components=components,
        penalties=penalties,
        target_symbol="BRAF",
        target_class="KINASE",
        engagement_gate_passed=True,
        engagement_score=81.5,
        quality_score=50.0,
        compound_name="Hit-42",
    )

    assert decision.action == DecisionAction.OPTIMIZE_PHARMACOKINETICS
    assert decision.status == DecisionStatus.CAUTION
    assert any("ames" in l.lower() or "mutagenic" in l.lower() for l in decision.critical_liabilities)
    assert any("herg" in l.lower() or "cardiotoxic" in l.lower() for l in decision.critical_liabilities)
    assert any("bioisosteric" in r.lower() or "herg" in r.lower() or "analogue" in r.lower() for r in decision.actionable_recommendations)


def test_structural_modification_required():
    """Verify that a compound with moderate binding triggers STRUCTURAL_MODIFICATION_REQUIRED."""
    components = {
        "binding_affinity": ComponentScore("Binding Affinity", {"pkd": 5.5}, 55.0, 0.30, 16.5, "Moderate"),
        "docking_quality": ComponentScore("Docking Quality", {"binding_energy_kcal_mol": -6.0, "h_bonds_count": 0}, 50.0, 0.25, 12.5, "Moderate"),
        "admet_safety": ComponentScore("ADMET Safety", {"ames_mutagenicity": "Negative", "herg_cardiotoxicity": "Low", "logs_solubility": -3.0}, 80.0, 0.20, 16.0, "Optimal"),
        "drug_likeness": ComponentScore("Drug-likeness", {"mw": 280.0, "qed": 0.75, "lipinski_violations": 0}, 80.0, 0.15, 12.0, "Optimal"),
        "target_confidence": ComponentScore("Target Confidence", {}, 60.0, 0.10, 6.0, "Moderate"),
    }
    decision = generate_scientific_decision(
        score=63.0,
        confidence=0.75,
        components=components,
        penalties=[],
        target_symbol="COX2",
        target_class="ENZYME",
        engagement_gate_passed=True,
        engagement_score=52.5,
        quality_score=78.0,
        compound_name="Scaffold-07",
    )

    assert decision.action == DecisionAction.STRUCTURAL_MODIFICATION_REQUIRED
    assert decision.status == DecisionStatus.QUALIFIED
    assert any("sar" in r.lower() or "mmp" in r.lower() or "hydrogen" in r.lower() for r in decision.actionable_recommendations)


def test_depenalize_and_discard_decoy():
    """Verify that a non-binding decoy or gated compound triggers DEPENALIZE_AND_DISCARD."""
    components = {
        "binding_affinity": ComponentScore("Binding Affinity", {"pkd": 3.5}, 20.0, 0.30, 6.0, "High Risk"),
        "docking_quality": ComponentScore("Docking Quality", {"binding_energy_kcal_mol": -3.5, "h_bonds_count": 0}, 25.0, 0.25, 6.25, "High Risk"),
        "admet_safety": ComponentScore("ADMET Safety", {"ames_mutagenicity": "Negative", "herg_cardiotoxicity": "Low", "logs_solubility": -1.5}, 90.0, 0.20, 18.0, "Optimal"),
        "drug_likeness": ComponentScore("Drug-likeness", {"mw": 150.0, "qed": 0.85, "lipinski_violations": 0}, 90.0, 0.15, 13.5, "Optimal"),
        "target_confidence": ComponentScore("Target Confidence", {}, 40.0, 0.10, 4.0, "High Risk"),
    }
    decision = generate_scientific_decision(
        score=38.0,
        confidence=0.60,
        components=components,
        penalties=[],
        target_symbol="EGFR",
        target_class="KINASE",
        engagement_gate_passed=False,
        engagement_score=22.5,
        quality_score=85.0,
        compound_name="Inert Molecule",
    )

    assert decision.action == DecisionAction.DEPENALIZE_AND_DISCARD
    assert decision.status == DecisionStatus.REJECT
    assert any("deprioritize" in r.lower() or "discard" in r.lower() for r in decision.actionable_recommendations)
    assert any("gate" in l.lower() for l in decision.critical_liabilities)


def test_calculate_miis_integrates_decision():
    """Verify that calculate_miis automatically includes a valid decision object in both v1.0 and v1.1."""
    # Test v1.1
    res_v11 = calculate_miis(
        affinity_data={"pkd": 8.0, "probability": 0.90},
        docking_data={"binding_energy_kcal_mol": -9.0, "h_bonds_count": 2},
        admet_data={"predictions": {"ames": {"prediction": "Negative"}, "herg": {"prediction": "Low Risk"}, "solubility": {"log_s": -3.5}}},
        descriptors={"mw": 350.0, "logp": 2.5, "tpsa": 65.0, "rotatable_bonds": 4, "hbd": 2, "hba": 4},
        target_symbol="EGFR",
        compound_name="Aspirin Analog",
        version="MIIS-1.1",
    )
    assert res_v11.decision is not None
    assert isinstance(res_v11.decision, ScientificDecision)
    d_dict = res_v11.to_dict()
    assert "decision" in d_dict
    assert d_dict["decision"]["action"] in [a.value for a in DecisionAction]
    assert d_dict["decision"]["status"] in [s.value for s in DecisionStatus]

    # Test v1.0
    res_v10 = calculate_miis(
        affinity_data={"pkd": 8.0, "probability": 0.90},
        docking_data={"binding_energy_kcal_mol": -9.0, "h_bonds_count": 2},
        target_symbol="EGFR",
        version="MIIS-1.0",
    )
    assert res_v10.decision is not None
    assert "decision" in res_v10.to_dict()


def test_intelligence_decision_api_endpoint(client: FlaskClient):
    """Verify POST /api/v1/intelligence/decision endpoint returns structured decision."""
    payload = {
        "smiles": "CC(=O)Oc1ccccc1C(=O)O",
        "name": "Aspirin",
        "target": "COX2",
        "scoring_version": "MIIS-1.1",
    }
    response = client.post("/api/v1/intelligence/decision", json=payload)
    assert response.status_code == 200
    data = response.get_json()
    assert data["target_symbol"] == "COX2"
    assert "decision" in data
    assert "action" in data["decision"]
    assert "action_label" in data["decision"]
    assert "status" in data["decision"]
    assert "executive_summary" in data["decision"]
    assert len(data["decision"]["key_strengths"]) > 0
    assert len(data["decision"]["actionable_recommendations"]) > 0


def test_analyze_route_includes_decision(client: FlaskClient):
    """Verify POST /api/v1/analyze includes decision inside miis object."""
    response = client.post("/api/v1/analyze", json={"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O", "target": "COX2"})
    assert response.status_code == 200
    data = response.get_json()
    assert "miis" in data
    assert "decision" in data["miis"]
    assert data["miis"]["decision"]["action"] in [a.value for a in DecisionAction]

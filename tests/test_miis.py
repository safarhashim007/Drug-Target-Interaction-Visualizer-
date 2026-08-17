"""
Comprehensive unit tests for the Molevia Interaction Intelligence Score (MIIS-1.0) engine.
"""

import pytest

from intelligence import (
    CandidatePriority,
    MIIS_VERSION,
    calculate_miis,
    classify_priority,
    prioritize_candidates,
)
from intelligence.normalization import (
    normalize_admet,
    normalize_binding_affinity,
    normalize_docking,
    normalize_druglikeness,
    normalize_target_confidence,
)
from intelligence.penalties import evaluate_penalties


# ── 1. Normalization Layer Tests ──────────────────────────────────────────


def test_normalize_binding_affinity_potent():
    data = {
        "prediction": {
            "affinity_score": 9.5,
            "binding_probability": 0.95,
            "classification": "Strong",
        }
    }
    score, raw, status = normalize_binding_affinity(data)
    assert 85.0 <= score <= 100.0
    assert "Potent" in status or "Favorable" in status
    assert raw["pkd"] == 9.5


def test_normalize_binding_affinity_weak():
    data = {
        "prediction": {
            "affinity_score": 4.0,
            "binding_probability": 0.10,
            "classification": "Weak",
        }
    }
    score, raw, status = normalize_binding_affinity(data)
    assert score <= 15.0
    assert "Weak" in status or "Suboptimal" in status


def test_normalize_binding_affinity_missing():
    score, raw, status = normalize_binding_affinity(None)
    assert score == 45.0
    assert raw["status"] == "Missing"


def test_normalize_docking_favorable():
    data = {
        "docking": {"binding_energy": -11.5, "engine": "AutoDock Vina"},
        "interactions": {
            "h_bonds": [{"donor": "N", "acceptor": "O"}],
            "hydrophobic_contacts": ["contact1", "contact2", "contact3"],
        },
    }
    score, raw, status = normalize_docking(data)
    assert score >= 90.0
    assert raw["binding_energy_kcal_mol"] == -11.5


def test_normalize_docking_unfavorable():
    data = {"docking": {"binding_energy": -3.5}}
    score, raw, status = normalize_docking(data)
    assert score == 0.0


def test_normalize_admet_safe():
    data = {
        "predictions": {
            "ames": {"prediction": "Non-mutagenic"},
            "herg": {"prediction": "Low risk"},
            "solubility": {"logs": -2.5},
            "hia": {"prediction": "High"},
            "bioavailability": {"percentage": 85},
        }
    }
    score, raw, status = normalize_admet(data)
    assert score >= 90.0
    assert "Favorable" in status


def test_normalize_admet_toxic():
    data = {
        "predictions": {
            "ames": {"prediction": "Mutagenic"},
            "herg": {"prediction": "High risk"},
            "solubility": {"logs": -6.8},
            "hia": {"prediction": "Low"},
            "bioavailability": {"percentage": 20},
        }
    }
    score, raw, status = normalize_admet(data)
    assert score <= 20.0
    assert "High Preclinical Safety Risk" in status


def test_normalize_druglikeness_ideal():
    desc = {"mw": 320.0, "logp": 2.1, "tpsa": 65.0, "hbd": 2, "hba": 4, "rot_bonds": 4, "qed": 0.88}
    dl = {"lipinski": {"passes": True, "violations": 0}, "veber": {"passes": True}, "ghose": {"passes": True}, "qed": 0.88}
    score, raw, status = normalize_druglikeness(desc, dl)
    assert score >= 90.0
    assert raw["lipinski_violations"] == 0


def test_normalize_druglikeness_poor():
    desc = {"mw": 650.0, "logp": 6.5, "tpsa": 160.0, "hbd": 7, "hba": 12, "rot_bonds": 14, "qed": 0.15}
    dl = {"lipinski": {"passes": False, "violations": 4}, "veber": {"passes": False}, "ghose": {"passes": False}, "qed": 0.15}
    score, raw, status = normalize_druglikeness(desc, dl)
    assert score <= 15.0


def test_normalize_target_confidence():
    score_curated, _, status_curated = normalize_target_confidence(None, "EGFR")
    assert score_curated >= 90.0
    assert "Curated" in status_curated

    score_custom, _, _ = normalize_target_confidence(None, "UNKNOWN_TARGET_XYZ")
    assert score_custom < 70.0


# ── 2. Risk Penalties Tests ───────────────────────────────────────────────


def test_evaluate_penalties_clean():
    penalties, total = evaluate_penalties(
        affinity_data={"prediction": {"affinity_score": 8.0}},
        docking_data={"docking": {"binding_energy": -8.5}},
        admet_data={"predictions": {"ames": {"prediction": "Non-mutagenic"}, "herg": {"prediction": "Low risk"}}},
        descriptors={"mw": 300},
        druglikeness_eval={"lipinski": {"violations": 0}},
    )
    assert len(penalties) == 0
    assert total == 0.0


def test_evaluate_penalties_with_liabilities():
    penalties, total = evaluate_penalties(
        affinity_data={"prediction": {"affinity_score": 3.8}},  # Penalty: 8.0
        docking_data={"docking": {"binding_energy": -4.2}},     # Penalty: 8.0
        admet_data={
            "predictions": {
                "ames": {"prediction": "Mutagenic"},           # Penalty: 15.0
                "herg": {"prediction": "High risk"},           # Penalty: 12.0
                "solubility": {"logs": -6.5},                  # Penalty: 8.0
            }
        },
        descriptors={"mw": 620},
        druglikeness_eval={"lipinski": {"violations": 3}},     # Penalty: 10.0
    )
    assert len(penalties) == 6
    assert total == 15.0 + 12.0 + 10.0 + 8.0 + 8.0 + 8.0


# ── 3. MIIS Invariants and Scoring Tests ─────────────────────────────────


def test_miis_ideal_compound():
    res = calculate_miis(
        affinity_data={"prediction": {"affinity_score": 9.2, "binding_probability": 0.94, "confidence": 0.92}},
        docking_data={"docking": {"binding_energy": -10.5, "confidence": 0.90}},
        admet_data={
            "predictions": {
                "ames": {"prediction": "Non-mutagenic", "confidence": 0.95},
                "herg": {"prediction": "Low risk", "confidence": 0.91},
                "solubility": {"logs": -2.8, "confidence": 0.88},
                "hia": {"prediction": "High", "confidence": 0.92},
                "bioavailability": {"percentage": 85},
            }
        },
        descriptors={"mw": 340.0, "logp": 2.4, "tpsa": 68.0, "hbd": 2, "hba": 4, "rot_bonds": 3, "qed": 0.85},
        druglikeness_eval={"lipinski": {"passes": True, "violations": 0}, "veber": {"passes": True}, "ghose": {"passes": True}, "qed": 0.85},
        target_symbol="EGFR",
        compound_name="Gefitinib-Analog",
        compound_smiles="COC1=C(C=C2C(=C1)N=CN=C2NC3=CC(=C(C=C3)F)Cl)OCCCN4CCOCC4",
    )

    # Invariants
    assert 0.0 <= res.score <= 100.0
    assert 0.0 <= res.raw_score <= 100.0
    assert 0.0 <= res.confidence <= 1.0
    assert res.score >= 80.0
    assert res.priority == CandidatePriority.HIGH
    assert res.version == MIIS_VERSION
    assert len(res.penalties) == 0
    assert len(res.explanations) >= 3


def test_miis_toxic_compound():
    res = calculate_miis(
        affinity_data={"prediction": {"affinity_score": 4.2, "binding_probability": 0.20}},
        docking_data={"docking": {"binding_energy": -3.8}},
        admet_data={
            "predictions": {
                "ames": {"prediction": "Mutagenic"},
                "herg": {"prediction": "High risk"},
                "solubility": {"logs": -7.2},
                "hia": {"prediction": "Low"},
                "bioavailability": {"percentage": 10},
            }
        },
        descriptors={"mw": 650.0, "logp": 6.8, "tpsa": 160.0, "hbd": 8, "hba": 14, "rot_bonds": 16, "qed": 0.12},
        druglikeness_eval={"lipinski": {"passes": False, "violations": 4}, "veber": {"passes": False}, "ghose": {"passes": False}, "qed": 0.12},
        target_symbol="EGFR",
        compound_name="Toxic-Lead",
    )

    assert 0.0 <= res.score <= 100.0
    assert res.score < 40.0
    assert res.priority == CandidatePriority.NOT_PRIORITIZED
    assert len(res.penalties) > 0


def test_miis_deterministic_repeatability():
    """Ensure identical inputs always produce identical MIIS scores."""
    kwargs = {
        "affinity_data": {"prediction": {"affinity_score": 7.5, "binding_probability": 0.78}},
        "docking_data": {"docking": {"binding_energy": -8.2}},
        "admet_data": {
            "predictions": {
                "ames": {"prediction": "Non-mutagenic"},
                "herg": {"prediction": "Low risk"},
                "solubility": {"logs": -3.5},
                "hia": {"prediction": "High"},
                "bioavailability": {"percentage": 75},
            }
        },
        "descriptors": {"mw": 280.0, "logp": 1.8, "tpsa": 55.0, "hbd": 1, "hba": 3, "rot_bonds": 2, "qed": 0.75},
        "target_symbol": "COX2",
    }
    run1 = calculate_miis(**kwargs)
    run2 = calculate_miis(**kwargs)

    assert run1.score == run2.score
    assert run1.confidence == run2.confidence
    assert run1.raw_score == run2.raw_score
    assert run1.priority == run2.priority
    assert run1.explanations == run2.explanations


def test_miis_handles_none_and_empty():
    """Ensure calculation never crashes on empty or None parameters."""
    res = calculate_miis()
    assert 0.0 <= res.score <= 100.0
    assert 0.0 <= res.confidence <= 1.0
    assert res.version == "MIIS-1.0"


# ── 4. Candidate Prioritization Engine Tests ──────────────────────────────


def test_prioritize_candidates_ranking():
    candidates = [
        {
            "name": "Weak-Candidate",
            "smiles": "C1=CC=CC=C1",
            "analysis_results": {
                "affinity": {"prediction": {"affinity_score": 4.5, "binding_probability": 0.30}},
                "docking": {"docking": {"binding_energy": -5.0}},
                "admet": {"predictions": {"ames": {"prediction": "Non-mutagenic"}, "herg": {"prediction": "Low risk"}}},
                "descriptors": {"mw": 120.0, "logp": 1.5, "qed": 0.45},
            },
        },
        {
            "name": "Potent-Candidate",
            "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
            "analysis_results": {
                "affinity": {"prediction": {"affinity_score": 9.4, "binding_probability": 0.95}},
                "docking": {"docking": {"binding_energy": -10.8}},
                "admet": {"predictions": {"ames": {"prediction": "Non-mutagenic"}, "herg": {"prediction": "Low risk"}, "solubility": {"logs": -2.2}}},
                "descriptors": {"mw": 320.0, "logp": 2.2, "qed": 0.86},
                "druglikeness": {"lipinski": {"violations": 0}, "veber": {"passes": True}},
            },
        },
        {
            "name": "Moderate-Candidate",
            "smiles": "CC1=CC=C(C=C1)S(=O)(=O)N",
            "analysis_results": {
                "affinity": {"prediction": {"affinity_score": 7.1, "binding_probability": 0.72}},
                "docking": {"docking": {"binding_energy": -7.8}},
                "admet": {"predictions": {"ames": {"prediction": "Non-mutagenic"}, "herg": {"prediction": "Low risk"}, "solubility": {"logs": -3.8}}},
                "descriptors": {"mw": 210.0, "logp": 1.2, "qed": 0.68},
            },
        },
    ]

    ranked = prioritize_candidates(candidates, target_symbol="EGFR")

    assert len(ranked) == 3
    # Top candidate should be the potent one
    assert ranked[0].rank == 1
    assert ranked[0].compound_name == "Potent-Candidate"
    assert ranked[0].miis.priority == CandidatePriority.HIGH

    # Second should be moderate
    assert ranked[1].rank == 2
    assert ranked[1].compound_name == "Moderate-Candidate"

    # Third should be weak
    assert ranked[2].rank == 3
    assert ranked[2].compound_name == "Weak-Candidate"

    # Scores must be strictly descending
    assert ranked[0].miis.score >= ranked[1].miis.score >= ranked[2].miis.score

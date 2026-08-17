"""
Unit tests for MIIS-1.1 Target-Aware Evidence Fusion and Hierarchical Gating.
"""

import pytest

from intelligence.models import CandidatePriority, ScoringVersion
from intelligence.scoring import calculate_miis
from intelligence.target_profiles import (
    TargetClass,
    get_target_profile,
    resolve_target_class,
)
from intelligence.prioritization import prioritize_candidates


def test_target_class_resolution():
    assert resolve_target_class("EGFR") == TargetClass.KINASE
    assert resolve_target_class("BRAF") == TargetClass.KINASE
    assert resolve_target_class("DRD2") == TargetClass.GPCR
    assert resolve_target_class("5HT2A") == TargetClass.GPCR
    assert resolve_target_class("BACE1") == TargetClass.PROTEASE
    assert resolve_target_class("COX2") == TargetClass.ENZYME
    assert resolve_target_class("KCNH2") == TargetClass.ION_CHANNEL
    assert resolve_target_class("UNKNOWN_TARGET_XYZ") == TargetClass.GENERIC


def test_target_profiles_completeness():
    for t_class in TargetClass:
        profile = get_target_profile(t_class.value)
        assert profile.engagement_weight > 0.0
        assert profile.quality_weight > 0.0
        assert profile.engagement_weight + profile.quality_weight == pytest.approx(1.0, abs=0.01)
        assert profile.aff_weight_in_eng + profile.dock_weight_in_eng == pytest.approx(1.0, abs=0.01)
        assert (
            profile.admet_weight_in_qual
            + profile.dl_weight_in_qual
            + profile.target_conf_weight_in_qual
            == pytest.approx(1.0, abs=0.01)
        )


def test_engagement_gate_confirmed_binder():
    # Potent EGFR kinase inhibitor
    affinity_data = {"pkd": 8.5, "probability": 0.95, "confidence": 0.90}
    docking_data = {"binding_energy": -9.2, "hbonds": 3, "hydrophobic_contacts": 6}
    admet_data = {"solubility": {"logs": -2.5}, "ames": {"mutagenic": False}, "herg": {"cardiotoxic": False}}
    descriptors = {"molecular_weight": 480.0, "logp": 3.2, "hbd": 2, "hba": 5, "rotatable_bonds": 7, "tpsa": 68.0, "qed": 0.75}

    res_1_1 = calculate_miis(
        affinity_data=affinity_data,
        docking_data=docking_data,
        admet_data=admet_data,
        descriptors=descriptors,
        target_symbol="EGFR",
        version="MIIS-1.1",
    )

    assert res_1_1.version == "MIIS-1.1"
    assert res_1_1.target_class == "KINASE"
    assert res_1_1.engagement_gate_passed is True
    assert res_1_1.gating_factor >= 0.50
    assert res_1_1.score >= 70.0


def test_engagement_gate_failed_and_penalized_for_decoy():
    # Drug-like small molecule with zero target affinity (e.g. Acetaminophen-like decoy against EGFR)
    affinity_data = {"pkd": 3.5, "probability": 0.10, "confidence": 0.70}
    docking_data = {"binding_energy": -4.2, "hbonds": 0, "hydrophobic_contacts": 1}
    # Clean ADMET and high drug-likeness
    admet_data = {"solubility": {"logs": -1.5}, "ames": {"mutagenic": False}, "herg": {"cardiotoxic": False}}
    descriptors = {"molecular_weight": 151.0, "logp": 0.9, "hbd": 2, "hba": 2, "rotatable_bonds": 1, "tpsa": 49.0, "qed": 0.85}

    res_1_1 = calculate_miis(
        affinity_data=affinity_data,
        docking_data=docking_data,
        admet_data=admet_data,
        descriptors=descriptors,
        target_symbol="EGFR",
        version="MIIS-1.1",
    )

    assert res_1_1.version == "MIIS-1.1"
    assert res_1_1.engagement_gate_passed is False
    assert res_1_1.gating_factor < 0.40
    # In MIIS-1.1, the gating failure prevents drug-likeness from creating a False Positive
    assert res_1_1.score < 50.0
    assert res_1_1.priority in (CandidatePriority.LOW, CandidatePriority.NOT_PRIORITIZED)


def test_type_ii_kinase_inhibitor_adaptation():
    # Lapatinib-like bulky Type II kinase inhibitor (MW=581 g/mol)
    affinity_data = {"pkd": 8.0, "probability": 0.92, "confidence": 0.88}
    docking_data = {"binding_energy": -9.1, "hbonds": 2, "hydrophobic_contacts": 5}
    admet_data = {"solubility": {"logs": -2.8}, "ames": {"mutagenic": False}, "herg": {"cardiotoxic": False}}
    descriptors = {"molecular_weight": 581.0, "logp": 4.5, "hbd": 2, "hba": 6, "rotatable_bonds": 9, "tpsa": 85.0, "qed": 0.45}

    res_1_1 = calculate_miis(
        affinity_data=affinity_data,
        docking_data=docking_data,
        admet_data=admet_data,
        descriptors=descriptors,
        target_symbol="EGFR",
        version="MIIS-1.1",
    )

    # In MIIS-1.1, kinase profile accommodates MW=581 without crushing the score
    assert res_1_1.engagement_gate_passed is True
    assert res_1_1.score >= 65.0
    assert res_1_1.priority in (CandidatePriority.HIGH, CandidatePriority.MODERATE)


def test_version_switch_backward_compatibility():
    kwargs = {
        "affinity_data": {"pkd": 7.5, "probability": 0.85},
        "docking_data": {"binding_energy": -8.5},
        "admet_data": {"solubility": {"logs": -2.0}},
        "descriptors": {"molecular_weight": 350.0, "logp": 2.5, "rotatable_bonds": 4, "tpsa": 60.0, "qed": 0.70},
        "target_symbol": "COX2",
    }

    res_v1_0 = calculate_miis(**kwargs, version="MIIS-1.0")
    assert res_v1_0.version == "MIIS-1.0"
    assert res_v1_0.target_class is None  # MIIS-1.0 has no target_class field populated

    res_v1_1 = calculate_miis(**kwargs, version="MIIS-1.1")
    assert res_v1_1.version == "MIIS-1.1"
    assert res_v1_1.target_class == "ENZYME"
    assert res_v1_1.engagement_gate_passed is not None


def test_prioritize_candidates_versioning():
    candidates = [
        {
            "name": "Candidate A",
            "smiles": "CC(=O)Oc1ccccc1C(=O)O",
            "analysis_results": {
                "affinity": {"pkd": 8.0},
                "docking": {"binding_energy": -8.8},
                "admet": {"solubility": {"logs": -1.8}},
                "descriptors": {"mw": 180.1, "logp": 1.2},
            },
        },
        {
            "name": "Candidate B",
            "smiles": "CC",
            "analysis_results": {
                "affinity": {"pkd": 4.0},
                "docking": {"binding_energy": -4.0},
                "admet": {"solubility": {"logs": -0.5}},
                "descriptors": {"mw": 30.0, "logp": 0.5},
            },
        },
    ]

    ranked_v1_0 = prioritize_candidates(candidates, target_symbol="EGFR", version="MIIS-1.0")
    assert ranked_v1_0[0].miis.version == "MIIS-1.0"

    ranked_v1_1 = prioritize_candidates(candidates, target_symbol="EGFR", version="MIIS-1.1")
    assert ranked_v1_1[0].miis.version == "MIIS-1.1"
    assert ranked_v1_1[0].miis.score > ranked_v1_1[1].miis.score

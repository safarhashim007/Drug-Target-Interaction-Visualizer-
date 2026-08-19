"""
Unit tests for MIIS-1.2 scoring engine and multi-modal integration.
"""

import pytest
from intelligence.models import CandidatePriority, ScoringVersion
from intelligence.scoring import calculate_miis


def test_miis_1_2_version_switch_and_schema():
    """Test calculate_miis with version='MIIS-1.2' produces complete payload."""
    smiles = "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1"  # Gefitinib
    affinity_data = {"prediction": {"affinity_score": 8.5, "binding_probability": 0.90, "classification": "Strong Binder"}}
    docking_data = {"docking": {"binding_affinity": -8.5, "contacts": 12}}
    admet_data = {"admet": {"solubility": {"logs": -4.2}, "herg_toxicity": {"risk": "Low"}}}
    descriptors = {"mw": 446.9, "logp": 3.8, "tpsa": 68.7, "hbd": 1, "hba": 6, "rot_bonds": 7, "fsp3": 0.4}

    res = calculate_miis(
        affinity_data=affinity_data,
        docking_data=docking_data,
        admet_data=admet_data,
        descriptors=descriptors,
        target_symbol="EGFR",
        compound_smiles=smiles,
        compound_name="Gefitinib",
        version=ScoringVersion.MIIS_1_2.value,
    )

    assert res.version == "MIIS-1.2"
    assert 0.0 <= res.score <= 100.0
    assert res.msi_result is not None
    assert res.applicability_domain is not None
    assert res.cross_modal_agreement is not None
    assert res.decision is not None

    # Serialization test
    d = res.to_dict()
    assert d["version"] == "MIIS-1.2"
    assert "msi_result" in d
    assert "applicability_domain" in d
    assert "cross_modal_agreement" in d


def test_miis_1_2_preserves_polypharmacology():
    """Test Lapatinib maintains high MIIS-1.2 score on EGFR."""
    lapatinib_smiles = "CS(=O)(=O)CCNCc1ccc(-c2ccc3ncnc(Nc4ccc(OCc5cccc(F)c5)c(Cl)c4)c3c2)o1"
    affinity_data = {"prediction": {"affinity_score": 8.7, "binding_probability": 0.93, "classification": "Strong Binder"}}
    docking_data = {"docking": {"binding_affinity": -9.8, "contacts": 15}}
    admet_data = {"admet": {"solubility": {"logs": -5.1}, "herg_toxicity": {"risk": "Low"}}}
    descriptors = {"mw": 581.1, "logp": 4.8, "tpsa": 105.0, "hbd": 2, "hba": 8, "rot_bonds": 9, "fsp3": 0.25}

    res_1_2 = calculate_miis(
        affinity_data=affinity_data,
        docking_data=docking_data,
        admet_data=admet_data,
        descriptors=descriptors,
        target_symbol="EGFR",
        compound_smiles=lapatinib_smiles,
        compound_name="Lapatinib",
        version="MIIS-1.2",
    )

    assert res_1_2.priority in (CandidatePriority.HIGH, CandidatePriority.MODERATE)
    assert res_1_2.score >= 65.0


def test_miis_1_2_suppresses_non_specific_decoy():
    """Test non-specific decoy (Acetaminophen on EGFR) is penalized by MSI and Concordance in MIIS-1.2."""
    acetaminophen_smiles = "CC(=O)Nc1ccc(O)cc1"
    # Even if an upstream sequence predictor gave false positive affinity 8.1
    affinity_data = {"prediction": {"affinity_score": 8.1, "binding_probability": 0.89, "classification": "Strong Binder"}}
    docking_data = {"docking": {"binding_affinity": -5.2, "contacts": 4}}
    admet_data = {"admet": {"solubility": {"logs": -1.8}}}
    descriptors = {"mw": 151.2, "logp": 0.9, "tpsa": 49.3, "hbd": 2, "hba": 2, "rot_bonds": 1, "fsp3": 0.1}

    res_1_1 = calculate_miis(
        affinity_data=affinity_data,
        docking_data=docking_data,
        admet_data=admet_data,
        descriptors=descriptors,
        target_symbol="EGFR",
        compound_smiles=acetaminophen_smiles,
        compound_name="Acetaminophen",
        version="MIIS-1.1",
    )

    res_1_2 = calculate_miis(
        affinity_data=affinity_data,
        docking_data=docking_data,
        admet_data=admet_data,
        descriptors=descriptors,
        target_symbol="EGFR",
        compound_smiles=acetaminophen_smiles,
        compound_name="Acetaminophen",
        version="MIIS-1.2",
    )

    # In MIIS-1.2, specificity gating and concordance attenuation reduce the decoy score significantly
    assert res_1_2.score < res_1_1.score
    assert res_1_2.msi_result["classification"] == "NON_SPECIFIC"

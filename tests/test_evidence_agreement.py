"""
Unit tests for Cross-Modal Evidence Agreement and Conflict Detection.
"""

import pytest
from evidence.agreement import evaluate_cross_modal_agreement
from evidence.models import CrossModalAgreementResult, CrossModalAgreementStatus
from specificity.models import (
    BackgroundDistribution,
    MSIResult,
    SpecificityClassification,
)


def _make_dummy_msi(classification: SpecificityClassification, score: float = 85.0) -> MSIResult:
    dist = BackgroundDistribution(5.0, 5.0, 0.5, 4.0, 6.0, 5, ["T1", "T2", "T3", "T4", "T5"])
    return MSIResult(
        target_symbol="EGFR",
        target_score=8.5,
        related_distribution=dist,
        unrelated_distribution=dist,
        combined_distribution=dist,
        specificity_margin_vs_unrelated_median=3.5,
        specificity_margin_vs_related_median=3.5,
        z_specificity_unrelated=2.0,
        z_specificity_combined=2.0,
        percentile_rank_unrelated=100.0,
        percentile_rank_combined=100.0,
        msi_score=score,
        classification=classification,
        confidence=0.85,
        interpretation="Specific test",
        is_family_selective=False,
        is_promiscuous=False,
    )


def test_consistent_evidence():
    """Test consistent modalities yield high agreement score and no conflicts."""
    affinity = {"prediction": {"affinity_score": 8.5}}
    docking = {"docking": {"binding_affinity": -9.5}}
    msi = _make_dummy_msi(SpecificityClassification.HIGHLY_SPECIFIC, 90.0)

    res = evaluate_cross_modal_agreement(affinity, docking, msi)

    assert isinstance(res, CrossModalAgreementResult)
    assert res.status == CrossModalAgreementStatus.CONSISTENT
    assert res.agreement_score >= 80.0
    assert res.attenuation_factor == 1.00
    assert len(res.conflicts) == 0


def test_affinity_docking_critical_conflict():
    """Test high affinity vs poor docking triggers conflict and score attenuation."""
    affinity = {"prediction": {"affinity_score": 9.2}}  # High affinity
    docking = {"docking": {"binding_affinity": -4.0}}   # Very weak docking
    msi = _make_dummy_msi(SpecificityClassification.HIGHLY_SPECIFIC, 85.0)

    res = evaluate_cross_modal_agreement(affinity, docking, msi)

    assert res.status == CrossModalAgreementStatus.CONFLICTING
    assert res.attenuation_factor <= 0.70
    assert any("3D Docking" in c.modalities for c in res.conflicts)


def test_affinity_promiscuous_msi_conflict():
    """Test strong affinity combined with non-specific MSI triggers promiscuity conflict."""
    affinity = {"prediction": {"affinity_score": 8.8}}
    docking = {"docking": {"binding_affinity": -8.5}}
    msi = _make_dummy_msi(SpecificityClassification.NON_SPECIFIC, 35.0)

    res = evaluate_cross_modal_agreement(affinity, docking, msi)

    assert res.status == CrossModalAgreementStatus.CONFLICTING
    assert res.specificity_affinity_concordance is False
    assert any(any("Target Specificity" in m for m in c.modalities) for c in res.conflicts)

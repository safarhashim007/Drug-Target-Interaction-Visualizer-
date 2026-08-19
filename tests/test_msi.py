"""
Unit tests for the Molevia Specificity Index (MSI) mathematics and statistical calibration.
"""

import pytest
from specificity.calibration import calibrate_msi_score, classify_specificity
from specificity.models import (
    BackgroundDistribution,
    SpecificityClassification,
    TargetEvaluation,
)
from specificity.specificity import (
    _calculate_percentile_rank,
    _compute_distribution,
    compute_msi,
)


def test_compute_distribution_statistics():
    """Test distribution statistics calculation."""
    evals = [
        TargetEvaluation("T1", "Target 1", "FAM", "CLASS", 5.0, 0.5, "M"),
        TargetEvaluation("T2", "Target 2", "FAM", "CLASS", 7.0, 0.7, "M"),
        TargetEvaluation("T3", "Target 3", "FAM", "CLASS", 9.0, 0.9, "M"),
    ]
    dist = _compute_distribution(evals)

    assert dist.count == 3
    assert dist.mean == 7.0
    assert dist.median == 7.0
    assert dist.min_val == 5.0
    assert dist.max_val == 9.0
    assert dist.std == 2.0


def test_percentile_rank_calculation():
    """Test empirical percentile rank logic."""
    scores = [4.0, 5.0, 6.0, 7.0, 8.0]
    
    assert _calculate_percentile_rank(3.0, scores) == 0.0
    assert _calculate_percentile_rank(8.5, scores) == 100.0
    assert _calculate_percentile_rank(6.0, scores) == 50.0


def test_calibrate_msi_score_monotonicity():
    """Verify that MSI score strictly increases with z-score and margin."""
    score_low = calibrate_msi_score(z_unrelated=0.0, margin_unrelated=0.0)
    score_mid = calibrate_msi_score(z_unrelated=1.0, margin_unrelated=0.8)
    score_high = calibrate_msi_score(z_unrelated=2.0, margin_unrelated=1.5)

    assert 0.0 <= score_low <= 100.0
    assert 0.0 <= score_mid <= 100.0
    assert 0.0 <= score_high <= 100.0

    assert score_low < score_mid < score_high


def test_family_selective_classification():
    """Test that a kinase inhibitor with EGFR=8.5, HER2=8.2, but DRD2/COX2=4.5 is classified as FAMILY_SELECTIVE."""
    req_eval = TargetEvaluation("EGFR", "EGFR", "Kinase", "KINASE", 8.5, 0.9, "H", is_requested=True)
    related = [
        TargetEvaluation("HER2", "HER2", "Kinase", "KINASE", 8.2, 0.85, "H", is_related=True),
        TargetEvaluation("BRAF", "BRAF", "Kinase", "KINASE", 8.0, 0.80, "H", is_related=True),
    ]
    unrelated = [
        TargetEvaluation("DRD2", "DRD2", "GPCR", "GPCR", 4.5, 0.3, "L"),
        TargetEvaluation("COX2", "COX2", "Enzyme", "ENZYME", 4.4, 0.3, "L"),
        TargetEvaluation("BACE1", "BACE1", "Protease", "PROTEASE", 4.6, 0.3, "L"),
    ]

    res = compute_msi(req_eval, related, unrelated)

    assert res.is_family_selective is True
    assert res.classification == SpecificityClassification.FAMILY_SELECTIVE
    assert res.msi_score >= 80.0
    assert "Expected family polypharmacology" in res.interpretation


def test_zero_variance_background():
    """Test background where all control targets have the identical score."""
    req_eval = TargetEvaluation("EGFR", "EGFR", "Kinase", "KINASE", 8.5, 0.9, "H", is_requested=True)
    related = [TargetEvaluation("HER2", "HER2", "Kinase", "KINASE", 5.0, 0.5, "M", is_related=True)]
    unrelated = [
        TargetEvaluation("DRD2", "DRD2", "GPCR", "GPCR", 5.0, 0.5, "M"),
        TargetEvaluation("COX2", "COX2", "Enzyme", "ENZYME", 5.0, 0.5, "M"),
        TargetEvaluation("BACE1", "BACE1", "Protease", "PROTEASE", 5.0, 0.5, "M"),
    ]

    res = compute_msi(req_eval, related, unrelated)

    # Should not throw zero-division error
    assert res.msi_score > 70.0
    assert res.classification in (SpecificityClassification.HIGHLY_SPECIFIC, SpecificityClassification.TARGET_PREFERRED)


def test_insufficient_background_targets():
    """Test behavior when too few background targets are provided."""
    req_eval = TargetEvaluation("EGFR", "EGFR", "Kinase", "KINASE", 8.5, 0.9, "H", is_requested=True)
    related = []
    unrelated = [TargetEvaluation("DRD2", "DRD2", "GPCR", "GPCR", 5.0, 0.5, "M")]

    res = compute_msi(req_eval, related, unrelated)

    assert res.classification == SpecificityClassification.INSUFFICIENT_EVIDENCE
    assert res.msi_score == 50.0

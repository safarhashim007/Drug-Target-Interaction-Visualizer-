"""
Unit tests for grounded evidence reliability scoring.
"""

import pytest
from evidence.applicability import evaluate_applicability_domain
from evidence.models import EvidenceProvenance, MethodType
from evidence.reliability import calculate_evidence_reliability


def test_reliability_trained_ml():
    """Test trained ML reliability scoring."""
    prov = EvidenceProvenance(
        method_type=MethodType.TRAINED_ML,
        method_name="RF Regressor",
        is_fallback=False,
        dataset="ChEMBL",
        metrics_summary={"r2": 0.88},
    )
    score, rationale = calculate_evidence_reliability(prov)
    assert score is not None
    assert 0.85 <= score <= 0.95
    assert "Supervised ML" in rationale


def test_reliability_fallback_with_ad_modulation():
    """Test empirical fallback reliability is reduced when out of applicability domain."""
    prov = EvidenceProvenance(
        method_type=MethodType.EMPIRICAL_FALLBACK,
        method_name="Empirical Docking",
        is_fallback=True,
    )
    ad_out = evaluate_applicability_domain("CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC")
    
    score, rationale = calculate_evidence_reliability(prov, applicability=ad_out)
    assert score is not None
    assert score < 0.65  # Base 0.65 attenuated by AD modifier

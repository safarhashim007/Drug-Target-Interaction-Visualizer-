"""
Standalone tests for Counterfactual Target Specificity workflows and edge cases.
"""

import pytest
from specificity.counterfactuals import evaluate_ctse
from specificity.models import SpecificityClassification


def test_ctse_custom_predictor():
    """Test CTSE with a deterministic mock predictor."""
    def mock_predictor(smiles: str, fasta: str):
        # Target with EGFR in fasta gets 8.5, others get 4.5
        if "EGFR" in fasta or len(fasta) > 1000:
            return {"prediction": {"affinity_score": 8.5, "binding_probability": 0.90}}
        return {"prediction": {"affinity_score": 4.5, "binding_probability": 0.40}}

    res = evaluate_ctse(
        smiles="CC1=CC=C(C=C1)C",
        requested_target="EGFR",
        predictor_func=mock_predictor,
        use_cache=False,
        parallel=False,
    )

    assert res.target_evaluation.affinity_score == 8.5
    assert res.msi.z_specificity_unrelated > 1.0
    assert res.msi.specificity_margin_vs_unrelated_median > 1.0
    assert res.msi.msi_score >= 80.0


def test_ctse_promiscuous_compound_mock():
    """Test that a compound with identical scores across all targets is flagged as non-specific."""
    def flat_predictor(smiles: str, fasta: str):
        return {"prediction": {"affinity_score": 7.5, "binding_probability": 0.85}}

    res = evaluate_ctse(
        smiles="CCN(CC)CC",
        requested_target="EGFR",
        predictor_func=flat_predictor,
        use_cache=False,
        parallel=False,
    )

    assert res.msi.is_promiscuous is True
    assert res.msi.classification == SpecificityClassification.NON_SPECIFIC
    assert res.msi.specificity_margin_vs_unrelated_median == 0.0
    assert res.msi.msi_score < 50.0


def test_ctse_unknown_target_fallback():
    """Test CTSE handles an unrecognized query target gracefully."""
    res = evaluate_ctse(
        smiles="CC(=O)O",
        requested_target="UNKNOWN_XYZ_TARGET",
        use_cache=False,
        parallel=False,
    )

    assert res.requested_target == "UNKNOWN_XYZ_TARGET"
    assert res.target_evaluation.symbol == "UNKNOWN_XYZ_TARGET"
    assert res.msi is not None

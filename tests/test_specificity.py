"""
Standalone tests for Counterfactual Target Specificity Engine (CTSE) & background panels.
"""

import pytest
from specificity.background_panel import (
    DEFAULT_CROSS_FAMILY_CONTROLS,
    get_counterfactual_panel,
)
from specificity.counterfactuals import _evaluate_single_target, evaluate_ctse
from specificity.models import (
    CTSEAnalysisResult,
    SpecificityClassification,
    TargetEvaluation,
)


def test_get_counterfactual_panel_egfr():
    """Test EGFR panel returns kinase related targets and diverse unrelated targets."""
    target_class, related, unrelated = get_counterfactual_panel("EGFR", max_related=3, max_unrelated=5)
    
    assert target_class == "KINASE"
    assert len(related) > 0
    assert len(unrelated) >= 3

    # Related should not contain EGFR itself
    assert all(r["symbol"].upper() != "EGFR" for r in related)
    # Unrelated should come from other classes
    assert all(u["symbol"].upper() != "EGFR" for u in unrelated)


def test_get_counterfactual_panel_gpcr():
    """Test DRD2 panel returns GPCR related targets and kinase/protease unrelated targets."""
    target_class, related, unrelated = get_counterfactual_panel("DRD2", max_related=3, max_unrelated=4)
    
    assert target_class == "GPCR"
    assert len(unrelated) >= 3
    assert all(u["symbol"].upper() != "DRD2" for u in unrelated)


def test_evaluate_single_target():
    """Test single target evaluation helper."""
    aspirin_smiles = "CC(=O)Oc1ccccc1C(=O)O"
    meta = {"symbol": "COX2", "name": "Cyclooxygenase-2", "family": "ENZYME"}
    
    eval_res = _evaluate_single_target(
        smiles=aspirin_smiles,
        target_meta=meta,
        is_requested=True,
        is_related=False,
        use_cache=False,
    )
    
    assert isinstance(eval_res, TargetEvaluation)
    assert eval_res.symbol == "COX2"
    assert eval_res.is_requested is True
    assert eval_res.is_related is False
    assert 3.0 <= eval_res.affinity_score <= 12.0
    assert 0.0 <= eval_res.binding_probability <= 1.0


def test_evaluate_ctse_end_to_end_aspirin():
    """Test complete CTSE evaluation for Aspirin against COX2."""
    aspirin_smiles = "CC(=O)Oc1ccccc1C(=O)O"
    result = evaluate_ctse(
        smiles=aspirin_smiles,
        requested_target="COX2",
        compound_name="Aspirin",
        max_related=2,
        max_unrelated=4,
        use_cache=False,
        parallel=True,
    )

    assert isinstance(result, CTSEAnalysisResult)
    assert result.requested_target == "COX2"
    assert result.target_evaluation.symbol == "COX2"
    assert len(result.unrelated_evaluations) >= 3
    assert result.msi is not None
    assert 0.0 <= result.msi.msi_score <= 100.0
    assert isinstance(result.msi.classification, SpecificityClassification)

    # Serialization test
    payload = result.to_dict()
    assert "msi" in payload
    assert "target_evaluation" in payload
    assert "unrelated_evaluations" in payload

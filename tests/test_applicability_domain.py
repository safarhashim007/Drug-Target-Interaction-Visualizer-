"""
Unit tests for small-molecule chemical space Applicability Domain (AD) evaluation.
"""

import pytest
from evidence.applicability import evaluate_applicability_domain
from evidence.models import (
    ApplicabilityDomainResult,
    ApplicabilityDomainStatus,
)


def test_standard_drug_in_domain():
    """Test standard drug (Aspirin) is IN_DOMAIN."""
    aspirin = "CC(=O)Oc1ccccc1C(=O)O"
    res = evaluate_applicability_domain(aspirin)

    assert isinstance(res, ApplicabilityDomainResult)
    assert res.status == ApplicabilityDomainStatus.IN_DOMAIN
    assert res.confidence_modifier == 1.00
    assert res.domain_score >= 90.0
    assert len(res.violations) == 0


def test_lipophilic_kinase_inhibitor_near_boundary():
    """Test large molecule (Lapatinib) is IN_DOMAIN or NEAR_DOMAIN_BOUNDARY."""
    lapatinib = "CS(=O)(=O)CCNCc1ccc(-c2ccc3ncnc(Nc4ccc(OCc5cccc(F)c5)c(Cl)c4)c3c2)o1"
    res = evaluate_applicability_domain(lapatinib)

    assert res.status in (ApplicabilityDomainStatus.IN_DOMAIN, ApplicabilityDomainStatus.NEAR_DOMAIN_BOUNDARY)
    assert res.confidence_modifier >= 0.80
    assert res.domain_score >= 60.0


def test_extreme_outlier_out_of_domain():
    """Test giant peptide-like poly-aromatic macrocycle or high MW entity is OUT_OF_DOMAIN."""
    # Huge synthetic carbon chain with extreme MW & LogP
    huge_smiles = "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC(=O)O"
    res = evaluate_applicability_domain(huge_smiles)

    assert res.status == ApplicabilityDomainStatus.OUT_OF_DOMAIN
    assert res.confidence_modifier < 0.70
    assert len(res.violations) > 0


def test_invalid_smiles_handling():
    """Test handling of completely invalid SMILES strings."""
    res = evaluate_applicability_domain("INVALID_SMILES_STRING_XYZ")

    assert res.status == ApplicabilityDomainStatus.UNKNOWN
    assert res.confidence_modifier <= 0.50

"""
Unit tests for Evidence Provenance and tracking functions.
"""

import pytest
from evidence.models import EvidenceProvenance, MethodType
from evidence.provenance import (
    build_admet_provenance,
    build_affinity_provenance,
    build_ctse_provenance,
    build_descriptors_provenance,
    build_docking_provenance,
)


def test_affinity_provenance():
    """Test affinity provenance generation."""
    prov = build_affinity_provenance(None)
    assert isinstance(prov, EvidenceProvenance)
    assert prov.method_type in (MethodType.TRAINED_ML, MethodType.HEURISTIC_ALGORITHM)
    assert prov.source is not None
    assert isinstance(prov.is_fallback, bool)

    data = prov.to_dict()
    assert "method_type" in data
    assert "is_fallback" in data


def test_docking_provenance():
    """Test docking provenance correctly exposes empirical fallback status."""
    prov = build_docking_provenance({"docking": {"engine": "AutoDock Vina"}})
    assert prov.method_type == MethodType.EMPIRICAL_FALLBACK
    assert prov.is_fallback is True
    assert "Empirical" in prov.method_name


def test_descriptors_provenance():
    """Test descriptors provenance."""
    prov = build_descriptors_provenance()
    assert prov.method_type == MethodType.PHYSICOCHEMICAL_CALCULATION
    assert prov.is_fallback is False
    assert "RDKit" in prov.source


def test_ctse_provenance():
    """Test CTSE provenance."""
    prov = build_ctse_provenance()
    assert prov.is_fallback is False
    assert "Specificity" in prov.method_name

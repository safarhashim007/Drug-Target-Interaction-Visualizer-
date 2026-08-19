"""
Data models and schemas for Evidence Provenance, Reliability, Applicability Domain,
and Cross-Modal Agreement.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from datetime import datetime, timezone
from enum import Enum
from typing import Any, Dict, List, Optional


class MethodType(str, Enum):
    """Categorization of computational methodology."""
    TRAINED_ML = "TRAINED_ML"
    PHYSICOCHEMICAL_CALCULATION = "PHYSICOCHEMICAL_CALCULATION"
    HEURISTIC_ALGORITHM = "HEURISTIC_ALGORITHM"
    EMPIRICAL_FALLBACK = "EMPIRICAL_FALLBACK"
    CURATED_DATABASE = "CURATED_DATABASE"
    SYNTHETIC_SIMULATION = "SYNTHETIC_SIMULATION"


class EvidenceType(str, Enum):
    """Scientific modality represented by an evidence record."""
    BINDING_AFFINITY = "BINDING_AFFINITY"
    DOCKING_STRUCTURE = "DOCKING_STRUCTURE"
    ADMET_SAFETY = "ADMET_SAFETY"
    DRUG_LIKENESS = "DRUG_LIKENESS"
    TARGET_SPECIFICITY = "TARGET_SPECIFICITY"
    TARGET_CURATION = "TARGET_CURATION"


class ApplicabilityDomainStatus(str, Enum):
    """Chemical space applicability domain classification."""
    IN_DOMAIN = "IN_DOMAIN"
    NEAR_DOMAIN_BOUNDARY = "NEAR_DOMAIN_BOUNDARY"
    OUT_OF_DOMAIN = "OUT_OF_DOMAIN"
    UNKNOWN = "UNKNOWN"


class CrossModalAgreementStatus(str, Enum):
    """Concordance status between independent biophysical and computational modalities."""
    CONSISTENT = "CONSISTENT"
    MODERATE_CONCORDANCE = "MODERATE_CONCORDANCE"
    CONFLICTING = "CONFLICTING"
    INDETERMINATE = "INDETERMINATE"


@dataclass(frozen=True)
class EvidenceProvenance:
    """Detailed provenance metadata tracking the origin of a computational value."""
    method_type: MethodType
    method_name: str
    is_fallback: bool
    source: str = "Molevia AI Core"
    model_version: Optional[str] = None
    dataset: Optional[str] = None
    training_date: Optional[str] = None
    metrics_summary: Optional[Dict[str, float]] = None
    timestamp: str = field(default_factory=lambda: datetime.now(timezone.utc).isoformat())

    def to_dict(self) -> Dict[str, Any]:
        return {
            "method_type": self.method_type.value,
            "method_name": self.method_name,
            "is_fallback": self.is_fallback,
            "source": self.source,
            "model_version": self.model_version,
            "dataset": self.dataset,
            "training_date": self.training_date,
            "metrics_summary": self.metrics_summary,
            "timestamp": self.timestamp,
        }


@dataclass(frozen=True)
class EvidenceRecord:
    """Individual scientific evidence record carrying raw value, provenance, and grounded reliability."""
    evidence_type: EvidenceType
    name: str
    value: Any
    normalized_value: float  # [0.0, 100.0]
    provenance: EvidenceProvenance
    reliability: Optional[float] = None  # [0.0, 1.0] or None if unverifiable
    reliability_rationale: Optional[str] = None
    metadata: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "evidence_type": self.evidence_type.value,
            "name": self.name,
            "value": self.value,
            "normalized_value": self.normalized_value,
            "provenance": self.provenance.to_dict(),
            "reliability": self.reliability,
            "reliability_rationale": self.reliability_rationale,
            "metadata": self.metadata,
        }


@dataclass(frozen=True)
class ApplicabilityDomainResult:
    """Evaluation of small-molecule chemical space applicability."""
    status: ApplicabilityDomainStatus
    confidence_modifier: float  # Multiplier [0.4, 1.0] to modulate confidence
    domain_score: float  # [0.0, 100.0]
    violations: List[str]
    properties_evaluated: Dict[str, Any]
    interpretation: str

    def to_dict(self) -> Dict[str, Any]:
        return {
            "status": self.status.value,
            "confidence_modifier": self.confidence_modifier,
            "domain_score": self.domain_score,
            "violations": self.violations,
            "properties_evaluated": self.properties_evaluated,
            "interpretation": self.interpretation,
        }


@dataclass(frozen=True)
class EvidenceConflict:
    """Identified contradiction between two or more computational modalities."""
    modalities: List[str]
    severity: str  # "CRITICAL", "MODERATE", "MINOR"
    reason: str
    recommendation: str

    def to_dict(self) -> Dict[str, Any]:
        return {
            "modalities": self.modalities,
            "severity": self.severity,
            "reason": self.reason,
            "recommendation": self.recommendation,
        }


@dataclass(frozen=True)
class CrossModalAgreementResult:
    """Comprehensive cross-modal concordance assessment."""
    status: CrossModalAgreementStatus
    agreement_score: float  # [0.0, 100.0]
    attenuation_factor: float  # Multiplier [0.5, 1.0] for MIIS confidence/score
    affinity_docking_delta: float
    specificity_affinity_concordance: bool
    conflicts: List[EvidenceConflict]
    interpretation: str

    def to_dict(self) -> Dict[str, Any]:
        return {
            "status": self.status.value,
            "agreement_score": self.agreement_score,
            "attenuation_factor": self.attenuation_factor,
            "affinity_docking_delta": self.affinity_docking_delta,
            "specificity_affinity_concordance": self.specificity_affinity_concordance,
            "conflicts": [c.to_dict() for c in self.conflicts],
            "interpretation": self.interpretation,
        }


@dataclass
class EvidenceQualityReport:
    """Aggregated evidence quality, provenance, and applicability payload."""
    records: Dict[str, EvidenceRecord]
    applicability_domain: ApplicabilityDomainResult
    cross_modal_agreement: CrossModalAgreementResult
    overall_reliability: float  # [0.0, 1.0]
    has_fallbacks: bool
    fallback_modalities: List[str]
    timestamp: str = field(default_factory=lambda: datetime.now(timezone.utc).isoformat())

    def to_dict(self) -> Dict[str, Any]:
        return {
            "records": {k: v.to_dict() for k, v in self.records.items()},
            "applicability_domain": self.applicability_domain.to_dict(),
            "cross_modal_agreement": self.cross_modal_agreement.to_dict(),
            "overall_reliability": self.overall_reliability,
            "has_fallbacks": self.has_fallbacks,
            "fallback_modalities": self.fallback_modalities,
            "timestamp": self.timestamp,
        }

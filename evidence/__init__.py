"""
Evidence Provenance, Reliability, Applicability Domain, and Cross-Modal Agreement Framework.
"""

from evidence.models import (
    ApplicabilityDomainResult,
    ApplicabilityDomainStatus,
    CrossModalAgreementResult,
    CrossModalAgreementStatus,
    EvidenceConflict,
    EvidenceProvenance,
    EvidenceQualityReport,
    EvidenceRecord,
    EvidenceType,
    MethodType,
)
from evidence.provenance import (
    build_admet_provenance,
    build_affinity_provenance,
    build_ctse_provenance,
    build_descriptors_provenance,
    build_docking_provenance,
)
from evidence.applicability import evaluate_applicability_domain
from evidence.reliability import calculate_evidence_reliability
from evidence.agreement import evaluate_cross_modal_agreement

__all__ = [
    "ApplicabilityDomainResult",
    "ApplicabilityDomainStatus",
    "CrossModalAgreementResult",
    "CrossModalAgreementStatus",
    "EvidenceConflict",
    "EvidenceProvenance",
    "EvidenceQualityReport",
    "EvidenceRecord",
    "EvidenceType",
    "MethodType",
    "build_admet_provenance",
    "build_affinity_provenance",
    "build_ctse_provenance",
    "build_descriptors_provenance",
    "build_docking_provenance",
    "evaluate_applicability_domain",
    "calculate_evidence_reliability",
    "evaluate_cross_modal_agreement",
]

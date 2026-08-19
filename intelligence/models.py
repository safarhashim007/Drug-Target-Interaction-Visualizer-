"""
Data models and typed structures for the Molevia Interaction Intelligence Score (MIIS).

Version: MIIS-1.0
Methodology: Molevia AI Computational Prioritization Framework
"""

from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Dict, List, Optional, TypedDict


class CandidatePriority(str, Enum):
    """Candidate prioritization tier based on calibrated MIIS thresholds."""
    HIGH = "HIGH"
    MODERATE = "MODERATE"
    LOW = "LOW"
    NOT_PRIORITIZED = "NOT_PRIORITIZED"


@dataclass(frozen=True)
class ComponentScore:
    """Represents an individual intelligence component contribution."""
    name: str
    raw_value: Any
    normalized_score: float  # Bounded [0.0, 100.0]
    weight: float           # Relative weight [0.0, 1.0]
    weighted_contribution: float  # normalized_score * weight
    status: str             # e.g., "Optimal", "Favorable", "Moderate", "Suboptimal", "High Risk"
    unit: Optional[str] = None


@dataclass(frozen=True)
class PenaltyDeduction:
    """Represents a scientifically grounded liability deduction."""
    category: str
    reason: str
    deduction: float
    severity: str  # "Critical", "Moderate", "Minor"


class ScoringVersion(str, Enum):
    """Supported MIIS scoring methodology versions."""
    MIIS_1_0 = "MIIS-1.0"
    MIIS_1_1 = "MIIS-1.1"
    MIIS_1_2 = "MIIS-1.2"


@dataclass
class MIISScoreResult:
    """Complete evaluation result from the MIIS computational engine."""
    score: float                      # Final calibrated score [0.0, 100.0]
    raw_score: float                  # Pre-penalty weighted sum [0.0, 100.0]
    confidence: float                 # Multi-modal evidence confidence [0.0, 1.0]
    priority: CandidatePriority       # Priority tier (HIGH, MODERATE, LOW, NOT_PRIORITIZED)
    priority_label: str               # Human-friendly label (e.g. "High-Priority Candidate")
    version: str                      # Engine version (e.g. "MIIS-1.0", "MIIS-1.1", or "MIIS-1.2")
    components: Dict[str, ComponentScore]
    penalties: List[PenaltyDeduction]
    total_penalty_deduction: float
    explanations: List[str]
    compound_smiles: Optional[str] = None
    compound_name: Optional[str] = None
    target_symbol: Optional[str] = None
    timestamp: Optional[str] = None
    target_class: Optional[str] = None
    engagement_gate_passed: Optional[bool] = None
    engagement_score: Optional[float] = None
    quality_score: Optional[float] = None
    gating_factor: Optional[float] = None
    decision: Optional[Any] = None
    msi_result: Optional[Dict[str, Any]] = None
    applicability_domain: Optional[Dict[str, Any]] = None
    cross_modal_agreement: Optional[Dict[str, Any]] = None
    evidence_quality: Optional[Dict[str, Any]] = None
    specificity_score: Optional[float] = None
    concordance_factor: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        """Serialize into a clean, JSON-serializable dictionary."""
        d = {
            "version": self.version,
            "score": round(self.score, 2),
            "raw_score": round(self.raw_score, 2),
            "confidence": round(self.confidence, 3),
            "priority": self.priority.value,
            "priority_label": self.priority_label,
            "total_penalty_deduction": round(self.total_penalty_deduction, 2),
            "components": {
                key: {
                    "name": comp.name,
                    "raw_value": comp.raw_value,
                    "normalized_score": round(comp.normalized_score, 2),
                    "weight": comp.weight,
                    "weighted_contribution": round(comp.weighted_contribution, 2),
                    "status": comp.status,
                    "unit": comp.unit,
                }
                for key, comp in self.components.items()
            },
            "penalties": [
                {
                    "category": p.category,
                    "reason": p.reason,
                    "deduction": round(p.deduction, 2),
                    "severity": p.severity,
                }
                for p in self.penalties
            ],
            "explanations": self.explanations,
            "compound_smiles": self.compound_smiles,
            "compound_name": self.compound_name,
            "target_symbol": self.target_symbol,
            "disclaimer": "MIIS is a computational prioritization score and is not a substitute for experimental validation.",
        }
        if self.target_class is not None:
            d["target_class"] = self.target_class
        if self.engagement_gate_passed is not None:
            d["engagement_gate_passed"] = self.engagement_gate_passed
        if self.engagement_score is not None:
            d["engagement_score"] = round(self.engagement_score, 2)
        if self.quality_score is not None:
            d["quality_score"] = round(self.quality_score, 2)
        if self.gating_factor is not None:
            d["gating_factor"] = round(self.gating_factor, 4)
        if self.decision is not None:
            d["decision"] = self.decision.to_dict() if hasattr(self.decision, "to_dict") else self.decision
        if self.msi_result is not None:
            d["msi_result"] = self.msi_result
        if self.applicability_domain is not None:
            d["applicability_domain"] = self.applicability_domain
        if self.cross_modal_agreement is not None:
            d["cross_modal_agreement"] = self.cross_modal_agreement
        if self.evidence_quality is not None:
            d["evidence_quality"] = self.evidence_quality
        if self.specificity_score is not None:
            d["specificity_score"] = round(self.specificity_score, 2)
        if self.concordance_factor is not None:
            d["concordance_factor"] = round(self.concordance_factor, 4)
        return d


@dataclass
class PrioritizedCandidate:
    """Ranked candidate entry within a multi-compound prioritization run."""
    rank: int
    compound_name: str
    compound_smiles: str
    target_symbol: str
    miis: MIISScoreResult

    def to_dict(self) -> Dict[str, Any]:
        return {
            "rank": self.rank,
            "compound_name": self.compound_name,
            "compound_smiles": self.compound_smiles,
            "target_symbol": self.target_symbol,
            "score": round(self.miis.score, 2),
            "confidence": round(self.miis.confidence, 3),
            "priority": self.miis.priority.value,
            "priority_label": self.miis.priority_label,
            "affinity_normalized": round(self.miis.components["binding_affinity"].normalized_score, 1),
            "docking_normalized": round(self.miis.components["docking_quality"].normalized_score, 1),
            "admet_normalized": round(self.miis.components["admet_safety"].normalized_score, 1),
            "druglikeness_normalized": round(self.miis.components["drug_likeness"].normalized_score, 1),
            "target_confidence_normalized": round(self.miis.components["target_confidence"].normalized_score, 1),
            "total_penalties": round(self.miis.total_penalty_deduction, 1),
            "summary_explanation": self.miis.explanations[0] if self.miis.explanations else "",
            "details": self.miis.to_dict(),
        }

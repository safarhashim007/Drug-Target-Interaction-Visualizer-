"""
Data models and type definitions for the Counterfactual Target Specificity Engine (CTSE)
and the Molevia Specificity Index (MSI).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from datetime import datetime, timezone
from enum import Enum
from typing import Any, Dict, List, Optional


class SpecificityClassification(str, Enum):
    """Classification of small-molecule target specificity."""
    HIGHLY_SPECIFIC = "HIGHLY_SPECIFIC"
    TARGET_PREFERRED = "TARGET_PREFERRED"
    FAMILY_SELECTIVE = "FAMILY_SELECTIVE"
    AMBIGUOUS = "AMBIGUOUS"
    NON_SPECIFIC = "NON_SPECIFIC"
    INSUFFICIENT_EVIDENCE = "INSUFFICIENT_EVIDENCE"


@dataclass(frozen=True)
class TargetEvaluation:
    """Evaluation result for a single target protein."""
    symbol: str
    name: str
    family: str
    target_class: str
    affinity_score: float  # pKd / pKi
    binding_probability: float
    classification: str
    is_requested: bool = False
    is_related: bool = False
    uniprot_id: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "symbol": self.symbol,
            "name": self.name,
            "family": self.family,
            "target_class": self.target_class,
            "affinity_score": self.affinity_score,
            "binding_probability": self.binding_probability,
            "classification": self.classification,
            "is_requested": self.is_requested,
            "is_related": self.is_related,
            "uniprot_id": self.uniprot_id,
        }


@dataclass(frozen=True)
class BackgroundDistribution:
    """Summary statistics for a background target group."""
    mean: float
    median: float
    std: float
    min_val: float
    max_val: float
    count: int
    target_symbols: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "mean": self.mean,
            "median": self.median,
            "std": self.std,
            "min": self.min_val,
            "max": self.max_val,
            "count": self.count,
            "target_symbols": self.target_symbols,
        }


@dataclass(frozen=True)
class MSIResult:
    """Complete Molevia Specificity Index (MSI) computation payload."""
    target_symbol: str
    target_score: float
    related_distribution: BackgroundDistribution
    unrelated_distribution: BackgroundDistribution
    combined_distribution: BackgroundDistribution
    specificity_margin_vs_unrelated_median: float
    specificity_margin_vs_related_median: float
    z_specificity_unrelated: float
    z_specificity_combined: float
    percentile_rank_unrelated: float
    percentile_rank_combined: float
    msi_score: float  # Calibrated [0.0, 100.0]
    classification: SpecificityClassification
    confidence: float  # [0.0, 1.0]
    interpretation: str
    is_family_selective: bool
    is_promiscuous: bool

    def to_dict(self) -> Dict[str, Any]:
        return {
            "target_symbol": self.target_symbol,
            "target_score": self.target_score,
            "related_distribution": self.related_distribution.to_dict(),
            "unrelated_distribution": self.unrelated_distribution.to_dict(),
            "combined_distribution": self.combined_distribution.to_dict(),
            "specificity_margin_vs_unrelated_median": self.specificity_margin_vs_unrelated_median,
            "specificity_margin_vs_related_median": self.specificity_margin_vs_related_median,
            "z_specificity_unrelated": self.z_specificity_unrelated,
            "z_specificity_combined": self.z_specificity_combined,
            "percentile_rank_unrelated": self.percentile_rank_unrelated,
            "percentile_rank_combined": self.percentile_rank_combined,
            "msi_score": self.msi_score,
            "classification": self.classification.value,
            "confidence": self.confidence,
            "interpretation": self.interpretation,
            "is_family_selective": self.is_family_selective,
            "is_promiscuous": self.is_promiscuous,
        }


@dataclass
class CTSEAnalysisResult:
    """Top-level container for a complete Counterfactual Target Specificity analysis."""
    compound_smiles: str
    compound_name: Optional[str]
    requested_target: str
    target_evaluation: TargetEvaluation
    related_evaluations: List[TargetEvaluation]
    unrelated_evaluations: List[TargetEvaluation]
    msi: MSIResult
    timestamp: str = field(default_factory=lambda: datetime.now(timezone.utc).isoformat())
    provenance: Optional[Dict[str, Any]] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "compound_smiles": self.compound_smiles,
            "compound_name": self.compound_name,
            "requested_target": self.requested_target,
            "target_evaluation": self.target_evaluation.to_dict(),
            "related_evaluations": [e.to_dict() for e in self.related_evaluations],
            "unrelated_evaluations": [e.to_dict() for e in self.unrelated_evaluations],
            "msi": self.msi.to_dict(),
            "timestamp": self.timestamp,
            "provenance": self.provenance,
        }

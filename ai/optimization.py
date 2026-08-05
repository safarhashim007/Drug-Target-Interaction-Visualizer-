"""
Multi-Objective Optimization Engine.

Provides multi-parameter scoring and Pareto optimality filtering
for candidate drug molecules using configurable weights.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional

from utils.logger import get_logger
from utils.profiler import profile_function

logger = get_logger(__name__)


@dataclass
class OptimizationWeights:
    """Configurable weights for multi-objective optimization (summing to ~1.0)."""

    binding_affinity: float = 0.25
    admet_score: float = 0.20
    stability_score: float = 0.15
    drug_likeness: float = 0.15
    synthetic_accessibility: float = 0.10
    toxicity_score: float = 0.10
    lipinski_compliance: float = 0.05

    def normalize(self) -> OptimizationWeights:
        """Ensure weights sum strictly to 1.0."""
        total = (
            self.binding_affinity
            + self.admet_score
            + self.stability_score
            + self.drug_likeness
            + self.synthetic_accessibility
            + self.toxicity_score
            + self.lipinski_compliance
        )
        if total <= 0:
            return OptimizationWeights()
        return OptimizationWeights(
            binding_affinity=round(self.binding_affinity / total, 4),
            admet_score=round(self.admet_score / total, 4),
            stability_score=round(self.stability_score / total, 4),
            drug_likeness=round(self.drug_likeness / total, 4),
            synthetic_accessibility=round(self.synthetic_accessibility / total, 4),
            toxicity_score=round(self.toxicity_score / total, 4),
            lipinski_compliance=round(self.lipinski_compliance / total, 4),
        )


@dataclass
class CandidateScore:
    """Multi-objective score breakdown for an individual candidate."""

    smiles: str
    transformation: str
    component_scores: Dict[str, float]
    total_score: float
    rank: int = 0
    classification: str = "Acceptable"  # "Excellent" | "Good" | "Acceptable" | "Poor"
    pareto_optimal: bool = True
    delta_score: float = 0.0


def _classify_score(score: float) -> str:
    if score >= 0.80:
        return "Excellent"
    elif score >= 0.65:
        return "Good"
    elif score >= 0.50:
        return "Acceptable"
    return "Poor"


class MultiObjectiveOptimizer:
    """Evaluates multi-parameter optimization scores across candidate compounds."""

    def __init__(self, weights: Optional[OptimizationWeights] = None) -> None:
        self.weights = (weights or OptimizationWeights()).normalize()

    @profile_function(operation="score_candidate")
    def score_candidate(
        self,
        smiles: str,
        transformation_name: str,
        components: Dict[str, float],
        baseline_score: float = 0.0,
    ) -> CandidateScore:
        """
        Compute weighted total score for a candidate molecule.

        Args:
            smiles: Candidate SMILES representation.
            transformation_name: Name of transformation that generated this candidate.
            components: Map of normalized scores [0.0 - 1.0] for each parameter.
            baseline_score: Total score of the baseline compound for delta calculation.
        """
        w = self.weights

        b_aff = components.get("binding_affinity", 0.5)
        admet = components.get("admet_score", 0.5)
        stab = components.get("stability_score", 0.5)
        d_like = components.get("drug_likeness", 0.5)
        sa_acc = components.get("synthetic_accessibility", 0.7)
        tox = components.get("toxicity_score", 0.8)
        lip = components.get("lipinski_compliance", 1.0)

        total = (
            w.binding_affinity * b_aff
            + w.admet_score * admet
            + w.stability_score * stab
            + w.drug_likeness * d_like
            + w.synthetic_accessibility * sa_acc
            + w.toxicity_score * tox
            + w.lipinski_compliance * lip
        )

        total = round(max(0.0, min(1.0, total)), 4)
        delta = round(total - baseline_score, 4)

        return CandidateScore(
            smiles=smiles,
            transformation=transformation_name,
            component_scores={
                "binding_affinity": round(b_aff, 2),
                "admet_score": round(admet, 2),
                "stability_score": round(stab, 2),
                "drug_likeness": round(d_like, 2),
                "synthetic_accessibility": round(sa_acc, 2),
                "toxicity_score": round(tox, 2),
                "lipinski_compliance": round(lip, 2),
            },
            total_score=total,
            classification=_classify_score(total),
            pareto_optimal=True,
            delta_score=delta,
        )

    def compute_pareto_frontier(self, candidates: List[CandidateScore]) -> List[CandidateScore]:
        """Mark Pareto-optimal candidates across component trade-offs."""
        n = len(candidates)
        if n == 0:
            return []

        for i in range(n):
            is_dominated = False
            score_i = candidates[i].component_scores
            for j in range(n):
                if i == j:
                    continue
                score_j = candidates[j].component_scores
                # j dominates i if j is >= in all components and > in at least one
                greater_equal = all(score_j[k] >= score_i[k] for k in score_i)
                strictly_greater = any(score_j[k] > score_i[k] for k in score_i)
                if greater_equal and strictly_greater:
                    is_dominated = True
                    break
            candidates[i].pareto_optimal = not is_dominated

        return candidates

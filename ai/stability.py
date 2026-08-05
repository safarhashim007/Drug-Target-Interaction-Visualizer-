"""
Multi-Vector Binding Stability Scoring Engine and Classifier.

Evaluates structural trajectory metrics, RMSD variance, H-bond persistence,
ligand mobility, and MM/GBSA binding energies to compute overall complex stability
score, simulation confidence, and qualitative stability classification.
"""

from dataclasses import dataclass, field
from typing import Any, Dict


@dataclass
class StabilityScore:
    """Standardized binding stability evaluation output."""

    overall_score: float
    confidence: float
    classification: str
    breakdown: Dict[str, float] = field(default_factory=dict)


class StabilityScorer:
    """Multi-vector trajectory stability evaluator."""

    def calculate_stability_score(
        self,
        trajectory_summary: Dict[str, Any],
        mmgbsa_result: Dict[str, float],
    ) -> StabilityScore:
        """
        Evaluate structural stability score and classify trajectory behavior.

        Args:
            trajectory_summary: Output dictionary from TrajectoryAnalyzer.analyze().
            mmgbsa_result: Output dictionary from EnergyAnalyzer.estimate_mmgbsa().

        Returns:
            StabilityScore instance containing overall_score, confidence, and classification.
        """
        mean_rmsd = trajectory_summary.get("mean_rmsd", 2.0)
        max_rmsd = trajectory_summary.get("max_rmsd", 3.0)
        hbond_persistence = trajectory_summary.get("hbond_persistence", 0.5)
        ligand_mobility = trajectory_summary.get("ligand_mobility_index", 1.5)
        delta_g = mmgbsa_result.get("delta_g_bind_kcal", -8.0)

        # 1. RMSD Stability Score (lower mean and max RMSD is better)
        # Optimal RMSD < 1.5Å -> 1.0; > 4.0Å -> 0.0
        rmsd_score = max(0.0, min(1.0, 1.0 - (mean_rmsd - 1.0) / 3.0))
        if max_rmsd > 4.5:
            rmsd_score *= 0.7  # Penalty for unbinding / large structural jumps

        # 2. Hydrogen Bond Score
        hbond_score = max(0.0, min(1.0, hbond_persistence))

        # 3. Ligand Mobility Score (lower mobility inside pocket is better)
        mobility_score = max(0.0, min(1.0, 1.0 - (ligand_mobility - 0.5) / 3.0))

        # 4. Energy Stability Score (more negative delta G is better)
        energy_score = max(0.0, min(1.0, abs(min(0.0, delta_g)) / 12.0))

        # Weighted Ensemble: RMSD (35%), H-Bonds (25%), Mobility (20%), Energy (20%)
        overall_score = round(
            0.35 * rmsd_score + 0.25 * hbond_score + 0.20 * mobility_score + 0.20 * energy_score,
            4,
        )
        overall_score = min(1.0, max(0.0, overall_score))

        # Qualitative Classification
        if overall_score >= 0.85:
            classification = "Highly Stable"
        elif overall_score >= 0.70:
            classification = "Stable"
        elif overall_score >= 0.50:
            classification = "Moderately Stable"
        else:
            classification = "Unstable"

        # Confidence is higher for longer simulation times and stable RMSD profiles
        total_frames = trajectory_summary.get("total_frames", 100)
        confidence = round(min(0.99, 0.75 + (total_frames / 2000.0)), 4)

        return StabilityScore(
            overall_score=overall_score,
            confidence=confidence,
            classification=classification,
            breakdown={
                "rmsd_stability": round(rmsd_score, 4),
                "hbond_persistence": round(hbond_score, 4),
                "ligand_mobility": round(mobility_score, 4),
                "energy_stability": round(energy_score, 4),
            },
        )


_GLOBAL_STABILITY_SCORER = StabilityScorer()


def calculate_stability_score(
    trajectory_summary: Dict[str, Any],
    mmgbsa_result: Dict[str, float],
) -> StabilityScore:
    """Helper entry point for calculating stability scores."""
    return _GLOBAL_STABILITY_SCORER.calculate_stability_score(trajectory_summary, mmgbsa_result)

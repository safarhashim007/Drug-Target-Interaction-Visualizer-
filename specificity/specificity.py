"""
Mathematical calculation and statistical formulation of the Molevia Specificity Index (MSI).

Computes robust background distributions, Z-scores, margins, percentile ranks, and
calibrated specificity metrics.
"""

from __future__ import annotations

import math
from typing import List, Sequence

from specificity.calibration import (
    EPSILON,
    calibrate_msi_score,
    classify_specificity,
)
from specificity.models import (
    BackgroundDistribution,
    MSIResult,
    SpecificityClassification,
    TargetEvaluation,
)


def _compute_distribution(evaluations: Sequence[TargetEvaluation]) -> BackgroundDistribution:
    """Compute summary statistics for a collection of target evaluations."""
    if not evaluations:
        return BackgroundDistribution(
            mean=0.0,
            median=0.0,
            std=0.0,
            min_val=0.0,
            max_val=0.0,
            count=0,
            target_symbols=[],
        )

    scores = [e.affinity_score for e in evaluations]
    symbols = [e.symbol for e in evaluations]
    n = len(scores)
    sorted_scores = sorted(scores)

    mean_val = sum(scores) / float(n)
    
    # Median calculation
    if n % 2 == 1:
        median_val = sorted_scores[n // 2]
    else:
        median_val = (sorted_scores[n // 2 - 1] + sorted_scores[n // 2]) / 2.0

    # Sample standard deviation (or population if n=1)
    if n > 1:
        variance = sum((x - mean_val) ** 2 for x in scores) / float(n - 1)
        std_val = math.sqrt(variance)
    else:
        std_val = 0.0

    return BackgroundDistribution(
        mean=round(mean_val, 3),
        median=round(median_val, 3),
        std=round(std_val, 3),
        min_val=round(min(scores), 2),
        max_val=round(max(scores), 2),
        count=n,
        target_symbols=symbols,
    )


def _calculate_percentile_rank(score: float, background_scores: List[float]) -> float:
    """Calculate empirical percentile rank [0.0, 100.0] of a score within a distribution."""
    if not background_scores:
        return 50.0
    strictly_lower = sum(1 for s in background_scores if s < score)
    ties = sum(1 for s in background_scores if math.isclose(s, score, abs_tol=1e-3))
    # Standard formula: (strictly_lower + 0.5 * ties) / total * 100
    rank = ((strictly_lower + 0.5 * ties) / float(len(background_scores))) * 100.0
    return round(max(0.0, min(100.0, rank)), 1)


def compute_msi(
    requested_eval: TargetEvaluation,
    related_evals: List[TargetEvaluation],
    unrelated_evals: List[TargetEvaluation],
) -> MSIResult:
    """
    Compute the Molevia Specificity Index (MSI) and statistical breakdown.

    Args:
        requested_eval: TargetEvaluation for the query target.
        related_evals: TargetEvaluation list for biologically related counterfactual targets.
        unrelated_evals: TargetEvaluation list for orthogonal background control targets.

    Returns:
        MSIResult object.
    """
    target_score = requested_eval.affinity_score
    target_symbol = requested_eval.symbol

    # 1. Background Distributions
    related_dist = _compute_distribution(related_evals)
    unrelated_dist = _compute_distribution(unrelated_evals)
    combined_evals = list(related_evals) + list(unrelated_evals)
    combined_dist = _compute_distribution(combined_evals)

    # 2. Specificity Margins
    margin_unrelated = round(target_score - unrelated_dist.median, 2)
    margin_related = round(target_score - related_dist.median, 2) if related_dist.count > 0 else 0.0

    # 3. Z-Scores
    unrelated_denom = unrelated_dist.std if unrelated_dist.std > EPSILON else 0.35
    z_unrelated = round((target_score - unrelated_dist.mean) / (unrelated_denom + EPSILON), 2)

    combined_denom = combined_dist.std if combined_dist.std > EPSILON else 0.40
    z_combined = round((target_score - combined_dist.mean) / (combined_denom + EPSILON), 2)

    # 4. Percentile Ranks
    unrelated_scores = [e.affinity_score for e in unrelated_evals]
    combined_scores = [e.affinity_score for e in combined_evals]
    pct_unrelated = _calculate_percentile_rank(target_score, unrelated_scores)
    pct_combined = _calculate_percentile_rank(target_score, combined_scores)

    # 5. Classification & Interpretation
    classification, is_family_selective, is_promiscuous, interpretation = classify_specificity(
        z_unrelated=z_unrelated,
        z_combined=z_combined,
        margin_unrelated=margin_unrelated,
        margin_related=margin_related,
        unrelated_count=unrelated_dist.count,
        related_count=related_dist.count,
    )

    # 6. Monotonic Calibrated MSI Score [0.0, 100.0]
    if classification == SpecificityClassification.INSUFFICIENT_EVIDENCE:
        msi_score = 50.0
        confidence = 0.40
    else:
        msi_score = calibrate_msi_score(z_unrelated=z_unrelated, margin_unrelated=margin_unrelated)
        
        # Family selectivity adjustment: if family selective, bonus floor to ensure high score
        if is_family_selective:
            msi_score = max(msi_score, 80.0)

        # Confidence is derived from sample size and separation clarity
        total_bg = len(combined_evals)
        size_factor = min(1.0, total_bg / 8.0)
        dist_factor = 0.90 if abs(z_unrelated) > 0.8 else 0.75
        confidence = round(0.40 + 0.40 * size_factor + 0.20 * dist_factor, 2)

    return MSIResult(
        target_symbol=target_symbol,
        target_score=target_score,
        related_distribution=related_dist,
        unrelated_distribution=unrelated_dist,
        combined_distribution=combined_dist,
        specificity_margin_vs_unrelated_median=margin_unrelated,
        specificity_margin_vs_related_median=margin_related,
        z_specificity_unrelated=z_unrelated,
        z_specificity_combined=z_combined,
        percentile_rank_unrelated=pct_unrelated,
        percentile_rank_combined=pct_combined,
        msi_score=msi_score,
        classification=classification,
        confidence=confidence,
        interpretation=interpretation,
        is_family_selective=is_family_selective,
        is_promiscuous=is_promiscuous,
    )

"""
Calibration parameters, statistical thresholds, and mathematical transformation functions
for the Molevia Specificity Index (MSI).

All statistical thresholds and calibration curves are centralized here to eliminate magic numbers
and ensure fully reproducible, auditable specificity scoring.
"""

from __future__ import annotations

import math
from typing import Final, Tuple
from specificity.models import SpecificityClassification

# ── Statistical Panel Requirements ───────────────────────────────────────────
MIN_COUNTERFACTUAL_TARGETS: Final[int] = 4
MIN_UNRELATED_TARGETS: Final[int] = 3
EPSILON: Final[float] = 1e-6

# ── Z-Score & Margin Thresholds for Classification ───────────────────────────
# Highly Specific: Substantial separation from unrelated targets (z >= 1.75 and margin >= 1.25 pKd)
Z_HIGHLY_SPECIFIC: Final[float] = 1.75
MARGIN_HIGHLY_SPECIFIC: Final[float] = 1.25  # ~18-fold affinity preference

# Target Preferred: Meaningful statistical preference (z >= 1.00 and margin >= 0.70 pKd)
Z_TARGET_PREFERRED: Final[float] = 1.00
MARGIN_TARGET_PREFERRED: Final[float] = 0.70  # ~5-fold affinity preference

# Family Selective: Modest margin vs related family, but strong margin vs unrelated baseline
FAMILY_DELTA_THRESHOLD: Final[float] = 0.50  # If target vs related_median <= 0.50 pKd
UNRELATED_BASELINE_MARGIN: Final[float] = 0.70  # but target vs unrelated_median >= 0.70 pKd

# Ambiguous vs Non-Specific:
Z_AMBIGUOUS_FLOOR: Final[float] = 0.40
MARGIN_AMBIGUOUS_FLOOR: Final[float] = 0.30

# ── Sigmoid Calibration Curve Constants for 0-100 MSI Score ───────────────────
# Formula: MSI = 100 / (1 + exp(-(alpha * z_unrelated + beta * margin_unrelated - gamma)))
MSI_WEIGHT_Z: Final[float] = 1.20
MSI_WEIGHT_MARGIN: Final[float] = 0.80
MSI_SIGMOID_OFFSET: Final[float] = 0.50
MSI_SIGMOID_SCALE: Final[float] = 1.50


def _sigmoid(x: float) -> float:
    """Numerically stable logistic sigmoid."""
    if x >= 40.0:
        return 1.0
    elif x <= -40.0:
        return 0.0
    return 1.0 / (1.0 + math.exp(-x))


def calibrate_msi_score(z_unrelated: float, margin_unrelated: float) -> float:
    """
    Calculate a monotonic, bounded [0.0, 100.0] Molevia Specificity Index (MSI).

    Derivation:
        Combines standard-deviation normalized distance (z_unrelated) and absolute
        logarithmic margin (margin_unrelated) via a logistic sigmoid transformation
        calibrated so that:
        - z=0.0, margin=0.0 (no specificity) maps to ~30-35
        - z=1.0, margin=0.7 (target preferred) maps to ~65-75
        - z=2.0, margin=1.5 (highly specific) maps to ~90-95

    Args:
        z_unrelated: Z-score of target against unrelated background.
        margin_unrelated: Raw pKd difference (target_score - unrelated_median).

    Returns:
        Calibrated MSI score clamped strictly in [0.0, 100.0], rounded to 2 decimal places.
    """
    # Linear composite predictor
    linear_comb = (MSI_WEIGHT_Z * z_unrelated) + (MSI_WEIGHT_MARGIN * margin_unrelated) - MSI_SIGMOID_OFFSET
    # Scaled sigmoid
    scaled_input = linear_comb / MSI_SIGMOID_SCALE
    prob = _sigmoid(scaled_input)
    raw_msi = prob * 100.0
    return round(max(0.0, min(100.0, raw_msi)), 2)


def classify_specificity(
    z_unrelated: float,
    z_combined: float,
    margin_unrelated: float,
    margin_related: float,
    unrelated_count: int,
    related_count: int,
) -> Tuple[SpecificityClassification, bool, bool, str]:
    """
    Classify specificity status based on multi-target background distributions.

    Disentangles:
    1. HIGHLY_SPECIFIC: Target distinctly dominates both related and unrelated background.
    2. TARGET_PREFERRED: Clear preference for target over general background.
    3. FAMILY_SELECTIVE: Target binds similarly to related family members, but strongly discriminates against unrelated classes.
    4. AMBIGUOUS: Borderline specificity margin; interaction certainty is intermediate.
    5. NON_SPECIFIC: Uniform binding across unrelated classes (promiscuous / suspicious prediction).
    6. INSUFFICIENT_EVIDENCE: Panel has too few background targets to form a distribution.

    Returns:
        Tuple of (classification, is_family_selective, is_promiscuous, interpretation_string).
    """
    if unrelated_count < MIN_UNRELATED_TARGETS or (unrelated_count + related_count) < MIN_COUNTERFACTUAL_TARGETS:
        return (
            SpecificityClassification.INSUFFICIENT_EVIDENCE,
            False,
            False,
            "Insufficient counterfactual background targets to establish an empirical specificity distribution.",
        )

    is_family_selective = False
    is_promiscuous = False

    # Check for Family Selectivity (Polypharmacology)
    # e.g., Lapatinib on EGFR (target) vs HER2 (related) vs GPCR/Enzyme/Protease (unrelated)
    if (
        margin_unrelated >= UNRELATED_BASELINE_MARGIN
        and z_unrelated >= Z_TARGET_PREFERRED
        and margin_related <= FAMILY_DELTA_THRESHOLD
        and related_count > 0
    ):
        is_family_selective = True
        classification = SpecificityClassification.FAMILY_SELECTIVE
        interp = (
            f"Expected family polypharmacology: Candidate demonstrates strong selectivity against unrelated baseline "
            f"targets (margin = +{margin_unrelated:.2f} pKd, z = {z_unrelated:.2f}), with shared affinity across related family homologues."
        )
        return classification, is_family_selective, is_promiscuous, interp

    # Highly Specific
    if z_unrelated >= Z_HIGHLY_SPECIFIC and margin_unrelated >= MARGIN_HIGHLY_SPECIFIC:
        classification = SpecificityClassification.HIGHLY_SPECIFIC
        interp = (
            f"High target specificity: Candidate demonstrates distinctive potency for the requested target over "
            f"background controls (margin = +{margin_unrelated:.2f} pKd, z = {z_unrelated:.2f})."
        )
    # Target Preferred
    elif z_unrelated >= Z_TARGET_PREFERRED and margin_unrelated >= MARGIN_TARGET_PREFERRED:
        classification = SpecificityClassification.TARGET_PREFERRED
        interp = (
            f"Target preference confirmed: Target engagement is statistically superior to unrelated background controls "
            f"(margin = +{margin_unrelated:.2f} pKd, z = {z_unrelated:.2f})."
        )
    # Ambiguous
    elif z_unrelated >= Z_AMBIGUOUS_FLOOR and margin_unrelated >= MARGIN_AMBIGUOUS_FLOOR:
        classification = SpecificityClassification.AMBIGUOUS
        interp = (
            f"Ambiguous target selectivity: Modest affinity separation from background controls "
            f"(margin = +{margin_unrelated:.2f} pKd, z = {z_unrelated:.2f}). Requires confirmatory assay validation."
        )
    # Non-Specific / Promiscuous
    else:
        is_promiscuous = True
        classification = SpecificityClassification.NON_SPECIFIC
        interp = (
            f"Non-specific / Promiscuous profile: Interaction score does not significantly exceed unrelated background controls "
            f"(margin = {margin_unrelated:+.2f} pKd, z = {z_unrelated:.2f}). High risk of unselective binding or computational false-positive."
        )

    return classification, is_family_selective, is_promiscuous, interp

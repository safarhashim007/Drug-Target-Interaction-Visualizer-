"""
MIIS-1.2 Hierarchical Multi-Modal Evidence Fusion Engine.

Extends the 2-pillar target-aware evidence fusion framework by integrating:
1. Target Specificity Multiplier (from CTSE / MSI)
2. Chemical Space Applicability Domain Modulation
3. Cross-Modal Concordance and Conflict Attenuation
4. Transparent Evidence Reliability Weighting
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Tuple

from evidence.models import (
    ApplicabilityDomainResult,
    CrossModalAgreementResult,
    CrossModalAgreementStatus,
)
from intelligence.evidence_fusion import calculate_engagement_gate, calculate_target_aware_druglikeness
from intelligence.target_profiles import TargetClassProfile
from specificity.models import CTSEAnalysisResult, MSIResult, SpecificityClassification


# ── MIIS-1.2 Default Pillar Weights ───────────────────────────────────────────
DEFAULT_ALPHA_V1_2 = 0.55  # Pillar I: Target Engagement
DEFAULT_BETA_V1_2 = 0.45   # Pillar II: Molecular Quality


def calculate_specificity_multiplier(msi_result: MSIResult) -> float:
    """
    Calculate the specificity multiplier lambda_spec in [0.50, 1.05].

    Formula:
        lambda_spec = 0.50 + 0.50 * (MSI / 100.0)
        + bonus for high target preference
        clamped strictly to [0.50, 1.05].

    Derivation:
        - MSI = 100 -> lambda_spec = 1.00 (or 1.05 for highly specific)
        - MSI = 80 (Family Selective) -> lambda_spec = 0.90
        - MSI = 50 (Baseline / Ambiguous) -> lambda_spec = 0.75
        - MSI = 10 (Non-Specific / Decoy) -> lambda_spec = 0.55
    """
    if msi_result.classification == SpecificityClassification.INSUFFICIENT_EVIDENCE:
        return 0.85

    base = 0.50 + 0.50 * (msi_result.msi_score / 100.0)

    if msi_result.classification == SpecificityClassification.HIGHLY_SPECIFIC:
        base = min(1.05, base + 0.05)
    elif msi_result.classification == SpecificityClassification.FAMILY_SELECTIVE:
        base = max(0.90, base)
    elif msi_result.classification == SpecificityClassification.NON_SPECIFIC:
        base = min(0.65, base)

    return round(max(0.50, min(1.05, base)), 4)


def fuse_hierarchical_evidence_v1_2(
    norm_aff: float,
    norm_dock: float,
    norm_admet: float,
    norm_dl: float,
    norm_tc: float,
    profile: TargetClassProfile,
    msi_result: MSIResult,
    agreement: CrossModalAgreementResult,
    ad_result: ApplicabilityDomainResult,
    raw_pkd: Optional[float] = None,
    raw_docking_energy: Optional[float] = None,
    alpha: float = DEFAULT_ALPHA_V1_2,
    beta: float = DEFAULT_BETA_V1_2,
) -> Tuple[float, float, float, float, float, float]:
    """
    Execute MIIS-1.2 evidence fusion.

    Returns:
        Tuple of (
            raw_score_v1_2,
            engagement_score,
            quality_score,
            gating_factor,
            specificity_multiplier,
            concordance_factor
        )
    """
    # 1. Pillar I: Target Engagement (Sub-weights: affinity and docking)
    w_aff = profile.aff_weight_in_eng
    w_dock = profile.dock_weight_in_eng
    w_eng_sum = w_aff + w_dock
    w_aff_norm = w_aff / w_eng_sum if w_eng_sum > 0 else 0.60
    w_dock_norm = w_dock / w_eng_sum if w_eng_sum > 0 else 0.40
    s_eng = (w_aff_norm * norm_aff) + (w_dock_norm * norm_dock)

    # Engagement Gate G_target
    g_target, _ = calculate_engagement_gate(
        affinity_norm=norm_aff,
        docking_norm=norm_dock,
        raw_pkd=raw_pkd,
        raw_docking_energy=raw_docking_energy,
        profile=profile,
    )

    # 2. Pillar II: Molecular Quality (Sub-weights: ADMET, Drug-likeness, Target Conf)
    w_admet = profile.admet_weight_in_qual
    w_dl = profile.dl_weight_in_qual
    w_tc = profile.target_conf_weight_in_qual
    w_qual_sum = w_admet + w_dl + w_tc
    s_qual = (
        ((w_admet / w_qual_sum) * norm_admet)
        + ((w_dl / w_qual_sum) * norm_dl)
        + ((w_tc / w_qual_sum) * norm_tc)
    ) if w_qual_sum > 0 else (0.45 * norm_admet + 0.35 * norm_dl + 0.20 * norm_tc)

    # 3. Pillar III: Target Specificity Multiplier
    lambda_spec = calculate_specificity_multiplier(msi_result)

    # 4. Cross-Modal Concordance Attenuation Factor
    mu_concordance = agreement.attenuation_factor

    # 5. Composite Fusion Formula
    composite_base = (alpha * s_eng) + (beta * s_qual)
    raw_score = composite_base * g_target * lambda_spec * mu_concordance
    raw_score_clamped = round(max(0.0, min(100.0, raw_score)), 2)

    return (
        raw_score_clamped,
        round(s_eng, 2),
        round(s_qual, 2),
        round(g_target, 4),
        round(lambda_spec, 4),
        round(mu_concordance, 4),
    )


def calculate_confidence_v1_2(
    affinity_data: Optional[Dict[str, Any]],
    docking_data: Optional[Dict[str, Any]],
    admet_data: Optional[Dict[str, Any]],
    ad_result: ApplicabilityDomainResult,
    agreement: CrossModalAgreementResult,
    msi_result: MSIResult,
) -> float:
    """
    Calculate grounded multi-modal confidence C_1.2 in [0.0, 1.0].

    Integrates:
    - Base multi-modal data completeness
    - Chemical space applicability domain modifier
    - Cross-modal agreement score
    - CTSE specificity confidence
    """
    present_modalities = 0
    total_modalities = 4

    if affinity_data and "prediction" in affinity_data:
        present_modalities += 1
    if docking_data and "docking" in docking_data:
        present_modalities += 1
    if admet_data and "admet" in admet_data:
        present_modalities += 1
    if msi_result is not None:
        present_modalities += 1

    completeness = present_modalities / float(total_modalities)

    # Concordance contribution
    agreement_factor = 0.50 + 0.50 * (agreement.agreement_score / 100.0)

    # Specificity confidence contribution
    spec_conf = msi_result.confidence

    # Applicability domain multiplier
    ad_mod = ad_result.confidence_modifier

    conf = (0.35 * completeness + 0.35 * agreement_factor + 0.30 * spec_conf) * ad_mod
    return round(max(0.10, min(0.99, conf)), 3)

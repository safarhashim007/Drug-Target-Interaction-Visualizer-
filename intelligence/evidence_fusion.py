"""
Hierarchical Evidence Fusion and Target-Engagement Gating Engine for MIIS-1.1.

Implements the two-pillar hierarchical decision architecture (Target Engagement Pillar
vs. Molecular Quality Pillar), target-engagement gating, target-aware drug-likeness,
and cross-modal concordance validation.
"""

import math
from typing import Any, Dict, List, Optional, Tuple

from intelligence.models import CandidatePriority, ComponentScore, PenaltyDeduction
from intelligence.penalties import evaluate_penalties
from intelligence.target_profiles import TargetClass, TargetClassProfile, get_target_profile


def _sigmoid(x: float) -> float:
    """Standard numerically stable logistic sigmoid function."""
    if x >= 40.0:
        return 1.0
    elif x <= -40.0:
        return 0.0
    return 1.0 / (1.0 + math.exp(-x))


def calculate_engagement_gate(
    affinity_norm: float,
    docking_norm: float,
    raw_pkd: Optional[float],
    raw_docking_energy: Optional[float],
    profile: TargetClassProfile,
) -> Tuple[float, bool]:
    """
    Compute Target-Engagement Gate probability G_target in [0.0, 1.0].

    Args:
        affinity_norm: Normalized binding affinity score [0.0, 100.0].
        docking_norm: Normalized docking score [0.0, 100.0].
        raw_pkd: Raw predicted or experimental pKd value.
        raw_docking_energy: Raw binding free energy in kcal/mol.
        profile: Calibrated TargetClassProfile.

    Returns:
        Tuple of (gating_factor [0.0, 1.0], gate_passed bool).
    """
    # 1. Evaluate affinity component of gate
    if raw_pkd is not None:
        # Sigmoid centered at target-class cutoff with scale gamma = 1.0
        g_aff = _sigmoid((raw_pkd - profile.pkd_cutoff) / 1.0)
    else:
        # Map from normalized score [0, 100] -> [0, 1]
        g_aff = _sigmoid((affinity_norm - 50.0) / 15.0)

    # 2. Evaluate docking component of gate
    if raw_docking_energy is not None:
        # Binding energy is negative: more negative = stronger
        # (-energy - (-cutoff)) -> positive if more negative than cutoff
        g_dock = _sigmoid((-raw_docking_energy - (-profile.dock_cutoff)) / 1.5)
    else:
        g_dock = _sigmoid((docking_norm - 50.0) / 15.0)

    # 3. Combine with profile weights
    g_target = profile.aff_weight_in_eng * g_aff + profile.dock_weight_in_eng * g_dock
    g_target = max(0.0, min(1.0, g_target))

    # Gate threshold: 0.40 is the minimum biophysical threshold for genuine binder evidence
    gate_passed = g_target >= 0.40

    return round(g_target, 4), gate_passed


def calculate_target_aware_druglikeness(
    descriptors: Optional[Dict[str, Any]],
    druglikeness_eval: Optional[Dict[str, Any]],
    profile: TargetClassProfile,
) -> Tuple[float, Dict[str, Any], str]:
    """
    Compute drug-likeness normalized score calibrated to target-class chemical space envelopes.

    For example, Kinase ATP-binding clefts accommodate MW up to 650 g/mol and rotatable bonds
    up to 12 without incurring standard small-molecule Lipinski violations.
    """
    if not descriptors:
        return 50.0, {"status": "Missing physicochemical data"}, "Suboptimal"

    mw = float(descriptors.get("molecular_weight", 350.0))
    logp = float(descriptors.get("logp", 2.5))
    hbd = int(descriptors.get("hbd", 2))
    hba = int(descriptors.get("hba", 4))
    rotbonds = int(descriptors.get("rotatable_bonds", 4))
    tpsa = float(descriptors.get("tpsa", 65.0))
    qed = float(descriptors.get("qed", 0.65)) if descriptors.get("qed") is not None else 0.65

    # 1. Target-Class Aware Molecular Weight Score
    if mw <= profile.max_mw_optimal:
        s_mw = 100.0
    elif mw <= profile.max_mw_allowed:
        # Linear degradation between optimal and allowed
        frac = (mw - profile.max_mw_optimal) / (profile.max_mw_allowed - profile.max_mw_optimal)
        s_mw = 100.0 - frac * 35.0
    else:
        # Steep penalty above allowed ceiling
        excess = mw - profile.max_mw_allowed
        s_mw = max(10.0, 65.0 - (excess / 50.0) * 30.0)

    # 2. Target-Class Aware Rotatable Bonds Score
    if rotbonds <= profile.max_rotbonds_optimal:
        s_rot = 100.0
    elif rotbonds <= profile.max_rotbonds_allowed:
        frac = (rotbonds - profile.max_rotbonds_optimal) / (profile.max_rotbonds_allowed - profile.max_rotbonds_optimal)
        s_rot = 100.0 - frac * 30.0
    else:
        s_rot = max(20.0, 70.0 - (rotbonds - profile.max_rotbonds_allowed) * 15.0)

    # 3. LogP Envelope Score
    if profile.logp_min <= logp <= profile.logp_max:
        s_logp = 100.0
    elif logp < profile.logp_min:
        s_logp = max(30.0, 100.0 - (profile.logp_min - logp) * 25.0)
    else:
        s_logp = max(20.0, 100.0 - (logp - profile.logp_max) * 30.0)

    # 4. QED & Polar Surface Area
    s_qed = qed * 100.0
    s_tpsa = 100.0 if tpsa <= 140.0 else max(20.0, 100.0 - (tpsa - 140.0) * 1.5)

    # Composite target-aware drug-likeness score
    score = 0.30 * s_mw + 0.25 * s_qed + 0.20 * s_logp + 0.15 * s_rot + 0.10 * s_tpsa
    score = max(0.0, min(100.0, score))

    if score >= 80.0:
        status = "Optimal"
    elif score >= 60.0:
        status = "Favorable"
    elif score >= 40.0:
        status = "Moderate"
    else:
        status = "Suboptimal"

    raw_details = {
        "molecular_weight": mw,
        "logp": logp,
        "rotatable_bonds": rotbonds,
        "tpsa": tpsa,
        "qed": qed,
        "target_class_envelope": profile.target_class.value,
        "score_mw": round(s_mw, 1),
        "score_rotbonds": round(s_rot, 1),
        "score_logp": round(s_logp, 1),
    }

    return round(score, 2), raw_details, status


def calculate_confidence_v1_1(
    affinity_norm: float,
    docking_norm: float,
    modalities_available: int,
    total_modalities: int = 5,
    affinity_data: Optional[Dict] = None,
    target_data: Optional[Dict] = None,
) -> float:
    """
    Compute Multi-Modal Evidentiary Confidence C_1.1 in [0.0, 1.0] with cross-modal concordance.
    """
    # 1. Modality Completeness (35%)
    c_completeness = modalities_available / float(total_modalities)

    # 2. Cross-Modal Signal Concordance (35%)
    # Checks divergence between binding affinity prediction and docking energy
    delta = abs(affinity_norm - docking_norm)
    # If delta = 0 -> 1.0; if delta >= 70 -> 0.0
    c_concordance = max(0.0, min(1.0, 1.0 - (delta / 70.0)))

    # 3. Model Predictor Certainty (15%)
    pred_conf = 0.70
    if affinity_data and isinstance(affinity_data, dict):
        pred_conf = float(affinity_data.get("confidence", 0.70))

    # 4. Target Curation Depth (15%)
    tgt_conf = 0.50
    if target_data and isinstance(target_data, dict):
        if target_data.get("uniprot_id"):
            tgt_conf = 0.90
        elif target_data.get("fasta"):
            tgt_conf = 0.75

    c_final = (
        0.35 * c_completeness
        + 0.35 * c_concordance
        + 0.15 * pred_conf
        + 0.15 * tgt_conf
    )
    return round(max(0.0, min(1.0, c_final)), 3)


def fuse_hierarchical_evidence(
    affinity_norm: float,
    docking_norm: float,
    admet_norm: float,
    druglikeness_norm: float,
    target_conf_norm: float,
    raw_pkd: Optional[float],
    raw_docking_energy: Optional[float],
    target_symbol: str,
    target_metadata: Optional[Dict[str, Any]] = None,
    penalties: Optional[List[PenaltyDeduction]] = None,
) -> Dict[str, Any]:
    """
    Execute Hierarchical Target-Aware Evidence Fusion for MIIS-1.1.

    Returns:
        Dictionary containing final_score, raw_score, engagement_score, quality_score,
        gating_factor, gate_passed, target_class, and component contributions.
    """
    profile = get_target_profile(target_symbol, target_metadata)

    # 1. Target Engagement Gate
    g_target, gate_passed = calculate_engagement_gate(
        affinity_norm=affinity_norm,
        docking_norm=docking_norm,
        raw_pkd=raw_pkd,
        raw_docking_energy=raw_docking_energy,
        profile=profile,
    )

    # 2. Pillar I: Target Engagement Score [0.0, 100.0]
    s_eng_raw = (
        profile.aff_weight_in_eng * affinity_norm
        + profile.dock_weight_in_eng * docking_norm
    )

    if gate_passed:
        s_engagement = s_eng_raw
        quality_multiplier = 1.0
    else:
        # Gating suppression: scale engagement by gate factor
        s_engagement = s_eng_raw * (g_target / 0.40)
        # Suppress molecular quality contribution to prevent non-binders from scoring high
        quality_multiplier = 0.20 + 0.80 * (g_target / 0.40)

    # 3. Pillar II: Molecular Quality Score [0.0, 100.0]
    s_quality_raw = (
        profile.admet_weight_in_qual * admet_norm
        + profile.dl_weight_in_qual * druglikeness_norm
        + profile.target_conf_weight_in_qual * target_conf_norm
    )
    s_quality = s_quality_raw * quality_multiplier

    # 4. Hierarchical Fusion
    raw_score = (
        profile.engagement_weight * s_engagement
        + profile.quality_weight * s_quality
    )

    # 5. Preclinical Liability Deductions
    total_penalty = sum(p.deduction for p in penalties) if penalties else 0.0
    final_score = max(0.0, min(100.0, raw_score - total_penalty))

    return {
        "final_score": round(final_score, 2),
        "raw_score": round(raw_score, 2),
        "engagement_score": round(s_engagement, 2),
        "quality_score": round(s_quality, 2),
        "gating_factor": g_target,
        "gate_passed": gate_passed,
        "target_class": profile.target_class.value,
        "target_profile": profile,
        "total_penalties": round(total_penalty, 2),
    }

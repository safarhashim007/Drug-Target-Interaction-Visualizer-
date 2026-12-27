"""
Core scoring engine for the Molevia Interaction Intelligence Score (MIIS).

Supports both:
- MIIS-1.0: Generic multi-modal additive scoring (reproducible baseline)
- MIIS-1.1: Target-aware hierarchical evidence fusion and gating (enhanced model)

Methodology: Molevia AI Computational Prioritization Framework
"""

from datetime import datetime, timezone
from typing import Any, Dict, Optional, Tuple

from intelligence.confidence import calculate_confidence
from intelligence.decision_engine import generate_scientific_decision
from intelligence.evidence_fusion import (
    calculate_confidence_v1_1,
    calculate_target_aware_druglikeness,
    fuse_hierarchical_evidence,
)
from intelligence.evidence_fusion_v1_2 import (
    calculate_confidence_v1_2,
    fuse_hierarchical_evidence_v1_2,
)
from intelligence.explanations import generate_explanations
from intelligence.models import (
    CandidatePriority,
    ComponentScore,
    MIISScoreResult,
    ScoringVersion,
)
from intelligence.normalization import (
    normalize_admet,
    normalize_binding_affinity,
    normalize_docking,
    normalize_druglikeness,
    normalize_target_confidence,
)
from intelligence.penalties import evaluate_penalties
from intelligence.target_profiles import get_target_profile

# ── MIIS-1.0 Fixed Component Weights (Sum = 1.00) ─────────────────────────
WEIGHT_BINDING_AFFINITY_V1_0 = 0.30
WEIGHT_DOCKING_QUALITY_V1_0 = 0.25
WEIGHT_ADMET_SAFETY_V1_0 = 0.20
WEIGHT_DRUG_LIKENESS_V1_0 = 0.15
WEIGHT_TARGET_CONFIDENCE_V1_0 = 0.10

# Aliases for backward compatibility
WEIGHT_BINDING_AFFINITY = WEIGHT_BINDING_AFFINITY_V1_0
WEIGHT_DOCKING_QUALITY = WEIGHT_DOCKING_QUALITY_V1_0
WEIGHT_ADMET_SAFETY = WEIGHT_ADMET_SAFETY_V1_0
WEIGHT_DRUG_LIKENESS = WEIGHT_DRUG_LIKENESS_V1_0
WEIGHT_TARGET_CONFIDENCE = WEIGHT_TARGET_CONFIDENCE_V1_0
MIIS_VERSION = "MIIS-1.0"

# ── Priority Thresholds ───────────────────────────────────────────────────
THRESHOLD_HIGH = 80.0
THRESHOLD_MODERATE = 60.0
THRESHOLD_LOW = 40.0


def classify_priority(score: float) -> Tuple[CandidatePriority, str]:
    """Classify candidate priority based on calibrated score thresholds."""
    if score >= THRESHOLD_HIGH:
        return CandidatePriority.HIGH, "High-Priority Candidate"
    elif score >= THRESHOLD_MODERATE:
        return CandidatePriority.MODERATE, "Moderate-Priority Candidate"
    elif score >= THRESHOLD_LOW:
        return CandidatePriority.LOW, "Low-Priority Candidate"
    else:
        return CandidatePriority.NOT_PRIORITIZED, "Not Prioritized / High Risk"


def _calculate_miis_v1_0(
    affinity_data: Optional[Dict[str, Any]] = None,
    docking_data: Optional[Dict[str, Any]] = None,
    admet_data: Optional[Dict[str, Any]] = None,
    descriptors: Optional[Dict[str, Any]] = None,
    druglikeness_eval: Optional[Dict[str, Any]] = None,
    target_data: Optional[Dict[str, Any]] = None,
    target_symbol: str = "EGFR",
    compound_smiles: Optional[str] = None,
    compound_name: Optional[str] = None,
) -> MIISScoreResult:
    """
    Original MIIS-1.0 scoring implementation (preserved 100% unchanged for backward compatibility).
    """
    target_symbol_clean = (target_symbol or "EGFR").strip().upper()

    # 1. Normalize Components [0.0, 100.0]
    norm_aff, raw_aff, status_aff = normalize_binding_affinity(affinity_data)
    norm_dock, raw_dock, status_dock = normalize_docking(docking_data)
    norm_admet, raw_admet, status_admet = normalize_admet(admet_data)
    norm_dl, raw_dl, status_dl = normalize_druglikeness(descriptors, druglikeness_eval)
    norm_tgt, raw_tgt, status_tgt = normalize_target_confidence(target_data, target_symbol_clean)

    # 2. Build Component Score Objects
    comp_affinity = ComponentScore(
        name="Binding Affinity",
        raw_value=raw_aff,
        normalized_score=norm_aff,
        weight=WEIGHT_BINDING_AFFINITY_V1_0,
        weighted_contribution=round(norm_aff * WEIGHT_BINDING_AFFINITY_V1_0, 2),
        status=status_aff,
        unit="pKd / Prob",
    )

    comp_docking = ComponentScore(
        name="Docking Quality",
        raw_value=raw_dock,
        normalized_score=norm_dock,
        weight=WEIGHT_DOCKING_QUALITY_V1_0,
        weighted_contribution=round(norm_dock * WEIGHT_DOCKING_QUALITY_V1_0, 2),
        status=status_dock,
        unit="kcal/mol",
    )

    comp_admet = ComponentScore(
        name="ADMET Safety",
        raw_value=raw_admet,
        normalized_score=norm_admet,
        weight=WEIGHT_ADMET_SAFETY_V1_0,
        weighted_contribution=round(norm_admet * WEIGHT_ADMET_SAFETY_V1_0, 2),
        status=status_admet,
        unit="Multi-parameter",
    )

    comp_druglikeness = ComponentScore(
        name="Drug-likeness",
        raw_value=raw_dl,
        normalized_score=norm_dl,
        weight=WEIGHT_DRUG_LIKENESS_V1_0,
        weighted_contribution=round(norm_dl * WEIGHT_DRUG_LIKENESS_V1_0, 2),
        status=status_dl,
        unit="QED / Ro5",
    )

    comp_target = ComponentScore(
        name="Target Confidence",
        raw_value=raw_tgt,
        normalized_score=norm_tgt,
        weight=WEIGHT_TARGET_CONFIDENCE_V1_0,
        weighted_contribution=round(norm_tgt * WEIGHT_TARGET_CONFIDENCE_V1_0, 2),
        status=status_tgt,
        unit="Evidence Score",
    )

    components = {
        "binding_affinity": comp_affinity,
        "docking_quality": comp_docking,
        "admet_safety": comp_admet,
        "drug_likeness": comp_druglikeness,
        "target_confidence": comp_target,
    }

    # 3. Compute Raw Weighted Sum
    raw_score = sum(c.weighted_contribution for c in components.values())
    raw_score = max(0.0, min(100.0, raw_score))

    # 4. Evaluate Preclinical Liabilities & Deductions
    penalties, total_deduction = evaluate_penalties(
        affinity_data or {},
        docking_data or {},
        admet_data or {},
        descriptors or {},
        druglikeness_eval or {},
    )

    # 5. Calculate Final Bounded Calibrated Score
    final_score = max(0.0, min(100.0, raw_score - total_deduction))

    # 6. Calculate Confidence Score
    confidence = calculate_confidence(
        affinity_data or {},
        docking_data or {},
        admet_data or {},
        descriptors or {},
        target_data or {},
        norm_aff,
        norm_dock,
    )

    # 7. Classify Priority Tier
    priority, priority_label = classify_priority(final_score)

    # 8. Synthesize Explanations
    explanations = generate_explanations(
        components, penalties, final_score, confidence, target_symbol_clean
    )

    # 9. Formulate Scientific Decision
    decision = generate_scientific_decision(
        score=round(final_score, 2),
        confidence=round(confidence, 3),
        components=components,
        penalties=penalties,
        target_symbol=target_symbol_clean,
        compound_name=compound_name,
    )

    return MIISScoreResult(
        score=round(final_score, 2),
        raw_score=round(raw_score, 2),
        confidence=round(confidence, 3),
        priority=priority,
        priority_label=priority_label,
        version=ScoringVersion.MIIS_1_0.value,
        components=components,
        penalties=penalties,
        total_penalty_deduction=round(total_deduction, 2),
        explanations=explanations,
        compound_smiles=compound_smiles,
        compound_name=compound_name,
        target_symbol=target_symbol_clean,
        timestamp=datetime.now(timezone.utc).isoformat(),
        decision=decision,
    )


def _calculate_miis_v1_1(
    affinity_data: Optional[Dict[str, Any]] = None,
    docking_data: Optional[Dict[str, Any]] = None,
    admet_data: Optional[Dict[str, Any]] = None,
    descriptors: Optional[Dict[str, Any]] = None,
    druglikeness_eval: Optional[Dict[str, Any]] = None,
    target_data: Optional[Dict[str, Any]] = None,
    target_symbol: str = "EGFR",
    compound_smiles: Optional[str] = None,
    compound_name: Optional[str] = None,
) -> MIISScoreResult:
    """
    MIIS-1.1: Target-Aware Hierarchical Evidence Fusion Scoring Engine.
    """
    target_symbol_clean = (target_symbol or "EGFR").strip().upper()
    profile = get_target_profile(target_symbol_clean, target_data)

    # 1. Normalize Modalities
    norm_aff, raw_aff, status_aff = normalize_binding_affinity(affinity_data)
    norm_dock, raw_dock, status_dock = normalize_docking(docking_data)
    norm_admet, raw_admet, status_admet = normalize_admet(admet_data)
    # Target-Aware Drug-likeness
    norm_dl, raw_dl, status_dl = calculate_target_aware_druglikeness(
        descriptors, druglikeness_eval, profile
    )
    norm_tgt, raw_tgt, status_tgt = normalize_target_confidence(target_data, target_symbol_clean)

    # Extract raw biophysical metrics for gating
    raw_pkd_val = raw_aff.get("pkd") if isinstance(raw_aff, dict) else None
    raw_dock_val = raw_dock.get("binding_energy_kcal_mol") if isinstance(raw_dock, dict) else None

    # 2. Evaluate Preclinical Liabilities & Deductions
    penalties, total_deduction = evaluate_penalties(
        affinity_data or {},
        docking_data or {},
        admet_data or {},
        descriptors or {},
        druglikeness_eval or {},
    )

    # 3. Execute Hierarchical Target-Aware Evidence Fusion
    fusion = fuse_hierarchical_evidence(
        affinity_norm=norm_aff,
        docking_norm=norm_dock,
        admet_norm=norm_admet,
        druglikeness_norm=norm_dl,
        target_conf_norm=norm_tgt,
        raw_pkd=raw_pkd_val,
        raw_docking_energy=raw_dock_val,
        target_symbol=target_symbol_clean,
        target_metadata=target_data,
        penalties=penalties,
    )

    final_score = fusion["final_score"]
    raw_score = fusion["raw_score"]
    gate_passed = fusion["gate_passed"]
    g_target = fusion["gating_factor"]
    engagement_score = fusion["engagement_score"]
    quality_score = fusion["quality_score"]

    # 4. Build Component Score Objects
    eff_aff_weight = profile.engagement_weight * profile.aff_weight_in_eng
    eff_dock_weight = profile.engagement_weight * profile.dock_weight_in_eng
    eff_admet_weight = profile.quality_weight * profile.admet_weight_in_qual
    eff_dl_weight = profile.quality_weight * profile.dl_weight_in_qual
    eff_tgt_weight = profile.quality_weight * profile.target_conf_weight_in_qual

    comp_affinity = ComponentScore(
        name="Binding Affinity",
        raw_value=raw_aff,
        normalized_score=norm_aff,
        weight=round(eff_aff_weight, 3),
        weighted_contribution=round(norm_aff * eff_aff_weight, 2),
        status=status_aff,
        unit="pKd / Prob",
    )

    comp_docking = ComponentScore(
        name="Docking Quality",
        raw_value=raw_dock,
        normalized_score=norm_dock,
        weight=round(eff_dock_weight, 3),
        weighted_contribution=round(norm_dock * eff_dock_weight, 2),
        status=status_dock,
        unit="kcal/mol",
    )

    comp_admet = ComponentScore(
        name="ADMET Safety",
        raw_value=raw_admet,
        normalized_score=norm_admet,
        weight=round(eff_admet_weight, 3),
        weighted_contribution=round(norm_admet * eff_admet_weight, 2),
        status=status_admet,
        unit="Multi-parameter",
    )

    comp_druglikeness = ComponentScore(
        name=f"Drug-likeness ({profile.target_class.value})",
        raw_value=raw_dl,
        normalized_score=norm_dl,
        weight=round(eff_dl_weight, 3),
        weighted_contribution=round(norm_dl * eff_dl_weight, 2),
        status=status_dl,
        unit="Target-Aware",
    )

    comp_target = ComponentScore(
        name="Target Confidence",
        raw_value=raw_tgt,
        normalized_score=norm_tgt,
        weight=round(eff_tgt_weight, 3),
        weighted_contribution=round(norm_tgt * eff_tgt_weight, 2),
        status=status_tgt,
        unit="Evidence Score",
    )

    components = {
        "binding_affinity": comp_affinity,
        "docking_quality": comp_docking,
        "admet_safety": comp_admet,
        "drug_likeness": comp_druglikeness,
        "target_confidence": comp_target,
    }

    # 5. Calculate Multi-Modal Confidence Score C_1.1
    avail_count = sum(
        1
        for v in [affinity_data, docking_data, admet_data, descriptors, target_data]
        if v is not None and (not isinstance(v, dict) or len(v) > 0)
    )
    confidence = calculate_confidence_v1_1(
        affinity_norm=norm_aff,
        docking_norm=norm_dock,
        modalities_available=max(1, avail_count),
        total_modalities=5,
        affinity_data=affinity_data,
        target_data=target_data,
    )

    # 6. Classify Priority Tier
    priority, priority_label = classify_priority(final_score)

    # 7. Synthesize Explanations with Target-Aware Intelligence
    explanations = generate_explanations(
        components, penalties, final_score, confidence, target_symbol_clean
    )
    # Append gating and target-profile insight
    if gate_passed:
        explanations.insert(
            0,
            f"Heuristic gate passed (G={g_target:.2f} >= 0.40): Internal score threshold met; target engagement is not established "
            f"for the {profile.target_class.value} context.",
        )
    else:
        explanations.insert(
            0,
            f"Heuristic gate not satisfied (G={g_target:.2f} < 0.40): Insufficient target-specific binding "
            f"evidence; score capped to prevent false-positive inflation.",
        )

    # 8. Formulate Scientific Decision
    decision = generate_scientific_decision(
        score=round(final_score, 2),
        confidence=round(confidence, 3),
        components=components,
        penalties=penalties,
        target_symbol=target_symbol_clean,
        target_class=profile.target_class.value,
        engagement_gate_passed=gate_passed,
        engagement_score=engagement_score,
        quality_score=quality_score,
        compound_name=compound_name,
    )

    return MIISScoreResult(
        score=round(final_score, 2),
        raw_score=round(raw_score, 2),
        confidence=round(confidence, 3),
        priority=priority,
        priority_label=priority_label,
        version=ScoringVersion.MIIS_1_1.value,
        components=components,
        penalties=penalties,
        total_penalty_deduction=round(total_deduction, 2),
        explanations=explanations,
        compound_smiles=compound_smiles,
        compound_name=compound_name,
        target_symbol=target_symbol_clean,
        timestamp=datetime.now(timezone.utc).isoformat(),
        target_class=profile.target_class.value,
        engagement_gate_passed=gate_passed,
        engagement_score=engagement_score,
        quality_score=quality_score,
        gating_factor=g_target,
        decision=decision,
    )


def _calculate_miis_v1_2(
    affinity_data: Optional[Dict[str, Any]] = None,
    docking_data: Optional[Dict[str, Any]] = None,
    admet_data: Optional[Dict[str, Any]] = None,
    descriptors: Optional[Dict[str, Any]] = None,
    druglikeness_eval: Optional[Dict[str, Any]] = None,
    target_data: Optional[Dict[str, Any]] = None,
    target_symbol: str = "EGFR",
    compound_smiles: Optional[str] = None,
    compound_name: Optional[str] = None,
    ctse_result: Optional[Any] = None,
) -> MIISScoreResult:
    """
    MIIS-1.2: Evidence-Aware Prioritization Engine with Counterfactual Target Specificity (CTSE),
    Chemical Space Applicability Domain Safeguards, and Cross-Modal Concordance Attenuation.
    """
    target_symbol_clean = (target_symbol or "EGFR").strip().upper()
    profile = get_target_profile(target_symbol_clean, target_data)

    # 1. Normalize Modalities
    norm_aff, raw_aff, status_aff = normalize_binding_affinity(affinity_data)
    norm_dock, raw_dock, status_dock = normalize_docking(docking_data)
    norm_admet, raw_admet, status_admet = normalize_admet(admet_data)
    norm_dl, raw_dl, status_dl = calculate_target_aware_druglikeness(
        descriptors, druglikeness_eval, profile
    )
    norm_tgt, raw_tgt, status_tgt = normalize_target_confidence(target_data, target_symbol_clean)

    # 2. Evaluate Chemical Space Applicability Domain
    from evidence.applicability import evaluate_applicability_domain

    smiles_for_eval = compound_smiles or "CC(=O)Oc1ccccc1C(=O)O"
    ad_result = evaluate_applicability_domain(smiles_for_eval, descriptors)

    # Extract raw biophysical metrics for gating
    raw_pkd_val = raw_aff.get("pkd") if isinstance(raw_aff, dict) else None
    raw_dock_val = raw_dock.get("binding_energy_kcal_mol") if isinstance(raw_dock, dict) else None

    # 3. Evaluate Counterfactual Target Specificity (CTSE / MSI)
    if ctse_result is not None and hasattr(ctse_result, "msi"):
        msi = ctse_result.msi
    elif ctse_result is not None and isinstance(ctse_result, dict) and "msi" in ctse_result:
        msi = ctse_result["msi"]
    elif compound_smiles:
        try:
            from specificity.counterfactuals import evaluate_ctse

            ctse_eval = evaluate_ctse(
                smiles=compound_smiles,
                requested_target=target_symbol_clean,
                compound_name=compound_name,
                use_cache=True,
                parallel=True,
                requested_affinity_override=raw_pkd_val,
            )
            msi = ctse_eval.msi
        except Exception:
            # Safe fallback if CTSE evaluation encounters error
            from specificity.models import TargetEvaluation
            from specificity.specificity import compute_msi

            dummy_target = TargetEvaluation(
                target_symbol_clean,
                target_symbol_clean,
                profile.target_class.value,
                profile.target_class.value,
                norm_aff / 10.0,
                0.5,
                "M",
                is_requested=True,
            )
            msi = compute_msi(dummy_target, [], [])
    else:
        from specificity.models import TargetEvaluation
        from specificity.specificity import compute_msi

        dummy_target = TargetEvaluation(
            target_symbol_clean,
            target_symbol_clean,
            profile.target_class.value,
            profile.target_class.value,
            norm_aff / 10.0,
            0.5,
            "M",
            is_requested=True,
        )
        msi = compute_msi(dummy_target, [], [])

    # 4. Evaluate Cross-Modal Evidence Agreement & Conflict Detection
    from evidence.agreement import evaluate_cross_modal_agreement

    agreement = evaluate_cross_modal_agreement(
        affinity_data=affinity_data,
        docking_data=docking_data,
        msi_result=msi if hasattr(msi, "msi_score") else None,
        admet_data=admet_data,
    )

    # Extract raw biophysical metrics for gating
    raw_pkd_val = raw_aff.get("pkd") if isinstance(raw_aff, dict) else None
    raw_dock_val = raw_dock.get("binding_energy_kcal_mol") if isinstance(raw_dock, dict) else None

    # 5. Evaluate Preclinical Liabilities & Deductions
    penalties, total_deduction = evaluate_penalties(
        affinity_data or {},
        docking_data or {},
        admet_data or {},
        descriptors or {},
        druglikeness_eval or {},
    )

    # 6. Execute MIIS-1.2 Multi-Modal Evidence Fusion
    (
        raw_score,
        engagement_score,
        quality_score,
        g_target,
        lambda_spec,
        mu_concordance,
    ) = fuse_hierarchical_evidence_v1_2(
        norm_aff=norm_aff,
        norm_dock=norm_dock,
        norm_admet=norm_admet,
        norm_dl=norm_dl,
        norm_tc=norm_tgt,
        profile=profile,
        msi_result=msi,
        agreement=agreement,
        ad_result=ad_result,
        raw_pkd=raw_pkd_val,
        raw_docking_energy=raw_dock_val,
    )

    final_score = max(0.0, min(100.0, raw_score - total_deduction))
    gate_passed = bool(g_target >= 0.40)

    # 7. Grounded Multi-Modal Confidence C_1.2
    confidence = calculate_confidence_v1_2(
        affinity_data=affinity_data,
        docking_data=docking_data,
        admet_data=admet_data,
        ad_result=ad_result,
        agreement=agreement,
        msi_result=msi,
    )

    priority, priority_label = classify_priority(final_score)

    # 8. Build Component Score Objects with Provenance
    eff_aff_weight = profile.engagement_weight * profile.aff_weight_in_eng
    eff_dock_weight = profile.engagement_weight * profile.dock_weight_in_eng
    eff_admet_weight = profile.quality_weight * profile.admet_weight_in_qual
    eff_dl_weight = profile.quality_weight * profile.dl_weight_in_qual
    eff_tgt_weight = profile.quality_weight * profile.target_conf_weight_in_qual

    components: Dict[str, ComponentScore] = {
        "binding_affinity": ComponentScore(
            name="Binding Affinity",
            raw_value=raw_aff,
            normalized_score=norm_aff,
            weight=round(eff_aff_weight, 3),
            weighted_contribution=round(norm_aff * eff_aff_weight, 2),
            status=status_aff,
            unit="pKd / Prob",
        ),
        "docking_quality": ComponentScore(
            name="Docking Quality",
            raw_value=raw_dock,
            normalized_score=norm_dock,
            weight=round(eff_dock_weight, 3),
            weighted_contribution=round(norm_dock * eff_dock_weight, 2),
            status=status_dock,
            unit="kcal/mol",
        ),
        "admet_safety": ComponentScore(
            name="ADMET Safety",
            raw_value=raw_admet,
            normalized_score=norm_admet,
            weight=round(eff_admet_weight, 3),
            weighted_contribution=round(norm_admet * eff_admet_weight, 2),
            status=status_admet,
            unit="Safety %",
        ),
        "drug_likeness": ComponentScore(
            name="Target-Aware Drug-Likeness",
            raw_value=raw_dl,
            normalized_score=norm_dl,
            weight=round(eff_dl_weight, 3),
            weighted_contribution=round(norm_dl * eff_dl_weight, 2),
            status=status_dl,
            unit="QED / Profile",
        ),
        "target_confidence": ComponentScore(
            name="Target Evidence",
            raw_value=raw_tgt,
            normalized_score=norm_tgt,
            weight=round(eff_tgt_weight, 3),
            weighted_contribution=round(norm_tgt * eff_tgt_weight, 2),
            status=status_tgt,
            unit="Evidence %",
        ),
        "target_specificity": ComponentScore(
            name="Target Specificity (MSI)",
            raw_value=msi.to_dict() if hasattr(msi, "to_dict") else msi,
            normalized_score=msi.msi_score if hasattr(msi, "msi_score") else 50.0,
            weight=0.15,
            weighted_contribution=round(
                (msi.msi_score if hasattr(msi, "msi_score") else 50.0) * 0.15, 2
            ),
            status=msi.classification.value if hasattr(msi, "classification") else "EVALUATED",
            unit="MSI [0-100]",
        ),
    }

    # 9. Synthesize Explanations
    explanations = generate_explanations(
        components, penalties, final_score, confidence, target_symbol_clean
    )
    if gate_passed:
        explanations.insert(
            0,
            f"Heuristic gate passed (G={g_target:.2f} >= 0.40): Internal score threshold met; target engagement is not established for the {profile.target_class.value} context.",
        )
    else:
        explanations.insert(
            0,
            f"Heuristic gate not satisfied (G={g_target:.2f} < 0.40): Score capped to prevent false-positive decoy inflation.",
        )

    # Add CTSE Specificity insight
    if hasattr(msi, "interpretation"):
        explanations.insert(1, f"Specificity Assessment: {msi.interpretation}")

    # 10. Formulate Enriched Scientific Decision
    decision = generate_scientific_decision(
        score=round(final_score, 2),
        confidence=round(confidence, 3),
        components=components,
        penalties=penalties,
        target_symbol=target_symbol_clean,
        target_class=profile.target_class.value,
        engagement_gate_passed=gate_passed,
        engagement_score=engagement_score,
        quality_score=quality_score,
        compound_name=compound_name,
        msi_result=msi,
        applicability_domain=ad_result,
        cross_modal_agreement=agreement,
    )

    return MIISScoreResult(
        score=round(final_score, 2),
        raw_score=round(raw_score, 2),
        confidence=round(confidence, 3),
        priority=priority,
        priority_label=priority_label,
        version=ScoringVersion.MIIS_1_2.value,
        components=components,
        penalties=penalties,
        total_penalty_deduction=round(total_deduction, 2),
        explanations=explanations,
        compound_smiles=compound_smiles,
        compound_name=compound_name,
        target_symbol=target_symbol_clean,
        timestamp=datetime.now(timezone.utc).isoformat(),
        target_class=profile.target_class.value,
        engagement_gate_passed=gate_passed,
        engagement_score=engagement_score,
        quality_score=quality_score,
        gating_factor=g_target,
        decision=decision,
        msi_result=msi.to_dict() if hasattr(msi, "to_dict") else msi,
        applicability_domain=ad_result.to_dict(),
        cross_modal_agreement=agreement.to_dict(),
        specificity_score=msi.msi_score if hasattr(msi, "msi_score") else 50.0,
        concordance_factor=mu_concordance,
    )


def calculate_miis(
    affinity_data: Optional[Dict[str, Any]] = None,
    docking_data: Optional[Dict[str, Any]] = None,
    admet_data: Optional[Dict[str, Any]] = None,
    descriptors: Optional[Dict[str, Any]] = None,
    druglikeness_eval: Optional[Dict[str, Any]] = None,
    target_data: Optional[Dict[str, Any]] = None,
    target_symbol: str = "EGFR",
    compound_smiles: Optional[str] = None,
    compound_name: Optional[str] = None,
    version: str = ScoringVersion.MIIS_1_0.value,
) -> MIISScoreResult:
    """
    Compute Molevia Interaction Intelligence Score (MIIS) for a compound-target pair.

    Args:
        affinity_data: Predicted binding affinity ($pK_d$, probability, classification).
        docking_data: Structure-based docking output (binding free energy, contacts).
        admet_data: Machine learning ADMET predictions (solubility, Ames, hERG, etc.).
        descriptors: Computed RDKit physicochemical descriptors (MW, LogP, TPSA, etc.).
        druglikeness_eval: Lipinski, Veber, Ghose filter results and QED.
        target_data: Target metadata and evidence records.
        target_symbol: Target gene symbol (e.g., 'EGFR', 'HER2', 'COX2').
        compound_smiles: SMILES string of the small molecule.
        compound_name: Drug name or identifier.
        version: Scoring engine methodology version ('MIIS-1.0', 'MIIS-1.1', or 'MIIS-1.2'). Default: 'MIIS-1.0'.

    Returns:
        MIISScoreResult dataclass instance containing final score, component breakdowns,
        penalties, confidence, priority classification, and deterministic explanations.
    """
    version_clean = (version or ScoringVersion.MIIS_1_0.value).strip()

    if version_clean == ScoringVersion.MIIS_1_0.value:
        return _calculate_miis_v1_0(
            affinity_data=affinity_data,
            docking_data=docking_data,
            admet_data=admet_data,
            descriptors=descriptors,
            druglikeness_eval=druglikeness_eval,
            target_data=target_data,
            target_symbol=target_symbol,
            compound_smiles=compound_smiles,
            compound_name=compound_name,
        )
    elif version_clean == ScoringVersion.MIIS_1_2.value:
        return _calculate_miis_v1_2(
            affinity_data=affinity_data,
            docking_data=docking_data,
            admet_data=admet_data,
            descriptors=descriptors,
            druglikeness_eval=druglikeness_eval,
            target_data=target_data,
            target_symbol=target_symbol,
            compound_smiles=compound_smiles,
            compound_name=compound_name,
        )
    else:
        return _calculate_miis_v1_1(
            affinity_data=affinity_data,
            docking_data=docking_data,
            admet_data=admet_data,
            descriptors=descriptors,
            druglikeness_eval=druglikeness_eval,
            target_data=target_data,
            target_symbol=target_symbol,
            compound_smiles=compound_smiles,
            compound_name=compound_name,
        )

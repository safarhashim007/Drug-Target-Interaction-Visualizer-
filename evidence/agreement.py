"""
Cross-Modal Evidence Agreement & Concordance Engine.

Performs rigorous cross-validation across independent computational modalities
(Sequence Affinity, 3D Docking, CTSE Target Specificity, and ADMET Safety)
to identify contradictions and apply appropriate score attenuation.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional
from evidence.models import (
    CrossModalAgreementResult,
    CrossModalAgreementStatus,
    EvidenceConflict,
)
from specificity.models import MSIResult, SpecificityClassification


def evaluate_cross_modal_agreement(
    affinity_data: Optional[Dict[str, Any]],
    docking_data: Optional[Dict[str, Any]],
    msi_result: Optional[MSIResult],
    admet_data: Optional[Dict[str, Any]] = None,
) -> CrossModalAgreementResult:
    """
    Evaluate concordance across Affinity, Docking, Specificity, and ADMET modalities.

    Args:
        affinity_data: Raw or parsed binding affinity payload.
        docking_data: Raw or parsed molecular docking payload.
        msi_result: Computed MSIResult from CTSE.
        admet_data: Optional ADMET payload.

    Returns:
        CrossModalAgreementResult object containing concordance status, score, attenuation,
        and explicit conflicts.
    """
    conflicts: List[EvidenceConflict] = []

    # 1. Extract Normalized / Scalar Values
    # Affinity pKd in [3.0, 11.0] -> norm to [0, 100] where 3=0, 9=100
    pkd: Optional[float] = None
    if affinity_data:
        pred = affinity_data.get("prediction", affinity_data)
        if isinstance(pred, dict) and "affinity_score" in pred:
            pkd = float(pred["affinity_score"])

    # Docking deltaG in [-14.0, -3.0] -> norm to [0, 100] where -3=0, -11=100
    delta_g: Optional[float] = None
    if docking_data:
        dock = docking_data.get("docking", docking_data)
        if isinstance(dock, dict) and "binding_affinity" in dock:
            delta_g = float(dock["binding_affinity"])

    # Convert to 0-100 scales for comparative delta
    affinity_norm = max(0.0, min(100.0, ((pkd - 4.0) / 5.0) * 100.0)) if pkd is not None else None
    docking_norm = max(0.0, min(100.0, ((-delta_g - 4.0) / 6.0) * 100.0)) if delta_g is not None else None

    affinity_docking_delta = 0.0
    if affinity_norm is not None and docking_norm is not None:
        affinity_docking_delta = round(abs(affinity_norm - docking_norm), 1)

    # 2. Check Modality Conflict 1: Strong Affinity vs Weak Docking
    if affinity_norm is not None and docking_norm is not None:
        if affinity_norm >= 75.0 and docking_norm <= 35.0:
            conflicts.append(
                EvidenceConflict(
                    modalities=["Binding Affinity", "3D Docking"],
                    severity="CRITICAL",
                    reason=(
                        f"Predicted high sequence affinity (pKd = {pkd:.2f}) contradicts unfavorable 3D docking "
                        f"pose energy (ΔG = {delta_g:.2f} kcal/mol). Likely pocket steric clash or sequence-only artifact."
                    ),
                    recommendation="Perform induced-fit docking or receptor conformational ensemble screening.",
                )
            )
        elif affinity_norm <= 35.0 and docking_norm >= 75.0:
            conflicts.append(
                EvidenceConflict(
                    modalities=["Binding Affinity", "3D Docking"],
                    severity="MODERATE",
                    reason=(
                        f"Favorable docking energy (ΔG = {delta_g:.2f} kcal/mol) contradicts low sequence affinity "
                        f"(pKd = {pkd:.2f})."
                    ),
                    recommendation="Verify active-site protonation state and contact pharmacophore.",
                )
            )

    # 3. Check Modality Conflict 2: High Target Affinity vs Non-Specific / Promiscuous MSI
    specificity_concordant = True
    if pkd is not None and msi_result is not None:
        if pkd >= 7.5 and msi_result.classification == SpecificityClassification.NON_SPECIFIC:
            specificity_concordant = False
            conflicts.append(
                EvidenceConflict(
                    modalities=["Binding Affinity", "Target Specificity (CTSE)"],
                    severity="CRITICAL",
                    reason=(
                        f"High nominal affinity (pKd = {pkd:.2f}) is computationally non-specific "
                        f"(MSI = {msi_result.msi_score:.1f}, margin = {msi_result.specificity_margin_vs_unrelated_median:+.2f} pKd). "
                        f"Compound binds promiscuously to unrelated background targets."
                    ),
                    recommendation="Prioritize counter-screening against off-target panel before progressing candidate.",
                )
            )
        elif pkd <= 5.5 and msi_result.classification == SpecificityClassification.HIGHLY_SPECIFIC:
            conflicts.append(
                EvidenceConflict(
                    modalities=["Binding Affinity", "Target Specificity (CTSE)"],
                    severity="MINOR",
                    reason="High specificity index observed on a low-affinity weak binder.",
                    recommendation="Optimize potency through fragment expansion while preserving selectivity handles.",
                )
            )

    # 4. Check Modality Conflict 3: Excellent Engagement vs Critical ADMET Toxicity
    if admet_data:
        admet_payload = admet_data.get("admet", admet_data)
        if isinstance(admet_payload, dict):
            herg = admet_payload.get("herg_toxicity", {})
            ames = admet_payload.get("mutagenicity", {})
            herg_high = isinstance(herg, dict) and herg.get("risk") in ("High", "Moderate-High")
            ames_pos = isinstance(ames, dict) and ames.get("prediction") in ("Positive", "Mutagenic")

            if (affinity_norm is not None and affinity_norm >= 70.0) and (herg_high or ames_pos):
                conflicts.append(
                    EvidenceConflict(
                        modalities=["Target Engagement", "ADMET Toxicology"],
                        severity="MODERATE",
                        reason="Potent target engagement accompanied by severe safety liabilities (hERG cardiotoxicity or Ames mutagenicity).",
                        recommendation="Structure-activity relationship (SAR) de-toxification optimization required.",
                    )
                )

    # 5. Synthesize Concordance Status, Score, and Attenuation
    critical_count = sum(1 for c in conflicts if c.severity == "CRITICAL")
    moderate_count = sum(1 for c in conflicts if c.severity == "MODERATE")

    if critical_count > 0:
        status = CrossModalAgreementStatus.CONFLICTING
        agreement_score = max(15.0, 50.0 - 20.0 * critical_count - 10.0 * moderate_count)
        attenuation_factor = 0.65
        interp = (
            f"Evidence Conflict Detected: {critical_count} critical discordance(s) observed between computational modalities. "
            f"Candidate reliability is attenuated."
        )
    elif moderate_count > 0 or affinity_docking_delta >= 30.0:
        status = CrossModalAgreementStatus.MODERATE_CONCORDANCE
        agreement_score = max(50.0, 80.0 - 12.0 * moderate_count)
        attenuation_factor = 0.88
        interp = "Moderate Concordance: Modalities generally align with minor biophysical discrepancies."
    elif affinity_norm is None or docking_norm is None:
        status = CrossModalAgreementStatus.INDETERMINATE
        agreement_score = 70.0
        attenuation_factor = 0.95
        interp = "Indeterminate Concordance: Insufficient multi-modal data for complete cross-validation."
    else:
        status = CrossModalAgreementStatus.CONSISTENT
        agreement_score = round(max(85.0, 100.0 - 0.4 * affinity_docking_delta), 1)
        attenuation_factor = 1.00
        interp = "High Multi-Modal Concordance: Sequence affinity, 3D docking, and specificity demonstrate harmonious evidence."

    return CrossModalAgreementResult(
        status=status,
        agreement_score=agreement_score,
        attenuation_factor=attenuation_factor,
        affinity_docking_delta=affinity_docking_delta,
        specificity_affinity_concordance=specificity_concordant,
        conflicts=conflicts,
        interpretation=interp,
    )

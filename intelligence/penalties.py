"""
Risk-penalty evaluation layer for the Molevia Interaction Intelligence Score (MIIS).

Applies scientifically grounded deductions for critical preclinical liabilities
(e.g., hERG cardiotoxicity, Ames mutagenicity, extreme insolubility, major Lipinski violations).
All penalty constants are centralized here for reproducible calibration.
"""

from typing import Any, Dict, List, Tuple

from intelligence.models import PenaltyDeduction

# ── Centralized Calibrated Penalty Constants ──────────────────────────────
PENALTY_AMES_MUTAGENICITY = 15.0
PENALTY_HERG_CARDIOTOXICITY = 12.0
PENALTY_MAJOR_LIPINSKI_VIOLATIONS = 10.0
PENALTY_POOR_SOLUBILITY = 8.0
PENALTY_UNFAVORABLE_DOCKING = 8.0
PENALTY_POOR_AFFINITY = 8.0


def evaluate_penalties(
    affinity_data: Dict[str, Any],
    docking_data: Dict[str, Any],
    admet_data: Dict[str, Any],
    descriptors: Dict[str, Any],
    druglikeness_eval: Dict[str, Any],
) -> Tuple[List[PenaltyDeduction], float]:
    """
    Evaluate actual preclinical liabilities from computed data and calculate total deductions.

    Returns:
        Tuple of (list_of_PenaltyDeduction_objects, total_deduction_sum)
    """
    penalties: List[PenaltyDeduction] = []

    # 1. Genotoxicity Alert: Ames Mutagenicity
    preds = admet_data.get("predictions", admet_data) if admet_data else {}
    ames = preds.get("ames", {})
    ames_pred = str(ames.get("prediction", "")).lower()
    if "mutagenic" in ames_pred and "non" not in ames_pred:
        penalties.append(
            PenaltyDeduction(
                category="Genotoxicity Liability",
                reason="Positive Ames test prediction indicates mutagenic DNA-reactivity hazard.",
                deduction=PENALTY_AMES_MUTAGENICITY,
                severity="Critical",
            )
        )

    # 2. Cardiac Safety: hERG Cardiotoxicity (QT Prolongation Risk)
    herg = preds.get("herg", {})
    herg_pred = str(herg.get("prediction", "")).lower()
    if "high" in herg_pred:
        penalties.append(
            PenaltyDeduction(
                category="Cardiotoxicity Liability",
                reason="High-risk hERG potassium channel inhibition liability (potential QT prolongation).",
                deduction=PENALTY_HERG_CARDIOTOXICITY,
                severity="Critical",
            )
        )

    # 3. Severe Bioavailability Barrier: Major Lipinski Violations (>= 3)
    dl = druglikeness_eval or {}
    lip = dl.get("lipinski", {})
    violations = lip.get("violations", 0) if isinstance(lip, dict) else 0
    if violations >= 3:
        penalties.append(
            PenaltyDeduction(
                category="Physicochemical Liability",
                reason=f"Severe violation of Rule-of-Five criteria ({violations} violations) impedes oral bioavailability.",
                deduction=PENALTY_MAJOR_LIPINSKI_VIOLATIONS,
                severity="Moderate",
            )
        )

    # 4. Formulation Barrier: Severe Insolubility (LogS < -6.0)
    sol = preds.get("solubility", {})
    logs = sol.get("logs")
    if logs is not None and float(logs) < -6.0:
        penalties.append(
            PenaltyDeduction(
                category="Solubility Liability",
                reason=f"Extreme aqueous insolubility (LogS = {float(logs):.2f}) presents severe precipitation and formulation barriers.",
                deduction=PENALTY_POOR_SOLUBILITY,
                severity="Moderate",
            )
        )

    # 5. Low Structural Fit: Unfavorable Docking Energy (delta_G > -5.0 kcal/mol)
    dock = docking_data.get("docking", docking_data) if docking_data else {}
    energy = dock.get("binding_energy")
    if energy is not None and float(energy) > -5.0:
        penalties.append(
            PenaltyDeduction(
                category="Structural Fit Liability",
                reason=f"Weak molecular docking binding free energy ({float(energy):.1f} kcal/mol) suggests steric clash or suboptimal cavity complement.",
                deduction=PENALTY_UNFAVORABLE_DOCKING,
                severity="Minor",
            )
        )

    # 6. Low Target Engagement: Suboptimal Binding Affinity (pKd < 4.5)
    pred_aff = affinity_data.get("prediction", affinity_data) if affinity_data else {}
    pkd = pred_aff.get("affinity_score")
    if pkd is not None and float(pkd) < 4.5:
        penalties.append(
            PenaltyDeduction(
                category="Target Engagement Liability",
                reason=f"Low predicted binding affinity (pKd = {float(pkd):.1f}) indicates sub-micromolar target potency.",
                deduction=PENALTY_POOR_AFFINITY,
                severity="Minor",
            )
        )

    total_deduction = sum(p.deduction for p in penalties)
    return penalties, total_deduction

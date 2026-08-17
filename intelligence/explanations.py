"""
Deterministic scientific explanation generator for the Molevia Interaction Intelligence Score (MIIS).

Generates traceable, human-readable scientific justifications explaining score drivers,
structural complement, preclinical liabilities, and evidentiary certainty without external LLMs.
"""

from typing import Dict, List

from intelligence.models import ComponentScore, PenaltyDeduction


def generate_explanations(
    components: Dict[str, ComponentScore],
    penalties: List[PenaltyDeduction],
    final_score: float,
    confidence: float,
    target_symbol: str,
) -> List[str]:
    """
    Generate 3 to 5 deterministic, evidence-based scientific rationales.

    Returns:
        List of formatted explanation strings.
    """
    explanations: List[str] = []

    aff = components.get("binding_affinity")
    dock = components.get("docking_quality")
    admet = components.get("admet_safety")
    dl = components.get("drug_likeness")
    tgt = components.get("target_confidence")

    # 1. Primary Binding Interaction Rationale
    if aff:
        pkd = aff.raw_value.get("pkd") if isinstance(aff.raw_value, dict) else None
        if aff.normalized_score >= 80.0:
            if pkd is not None:
                explanations.append(
                    f"Strong predicted binding affinity (pKd = {pkd:.1f}) against {target_symbol} contributed significantly to candidate prioritization."
                )
            else:
                explanations.append(
                    f"High predicted binding probability against {target_symbol} contributed positively to the overall score."
                )
        elif aff.normalized_score >= 60.0:
            explanations.append(
                f"Moderate target binding affinity against {target_symbol} provides supportive therapeutic potency."
            )
        else:
            explanations.append(
                f"Suboptimal predicted binding affinity against {target_symbol} limits overall candidate potency."
            )

    # 2. 3D Docking Structural Complement
    if dock:
        energy = dock.raw_value.get("binding_energy_kcal_mol") if isinstance(dock.raw_value, dict) else None
        hbonds = dock.raw_value.get("h_bonds_count", 0) if isinstance(dock.raw_value, dict) else 0
        if dock.normalized_score >= 75.0:
            energy_txt = f" ({energy:.1f} kcal/mol)" if energy is not None else ""
            hbond_txt = f" stabilized by {hbonds} key hydrogen bond(s)" if hbonds > 0 else ""
            explanations.append(
                f"Structure-based molecular docking confirms favorable binding free energy{energy_txt}{hbond_txt} in the target active site."
            )
        elif dock.normalized_score >= 50.0:
            explanations.append(
                f"Docking simulation indicates an acceptable binding pose with moderate active site accommodation."
            )
        else:
            explanations.append(
                f"Docking reveals potential steric hindrance or unfavorable binding free energy in the active pocket."
            )

    # 3. ADMET Safety & Preclinical Viability
    if admet:
        ames = admet.raw_value.get("ames_mutagenicity", "") if isinstance(admet.raw_value, dict) else ""
        herg = admet.raw_value.get("herg_cardiotoxicity", "") if isinstance(admet.raw_value, dict) else ""
        if admet.normalized_score >= 80.0:
            explanations.append(
                "Comprehensive ADMET predictions indicate a favorable safety profile with low mutagenic and cardiotoxic liabilities."
            )
        elif admet.normalized_score >= 60.0:
            explanations.append(
                "ADMET pharmacokinetic indicators demonstrate acceptable absorption and oral bioavailability with manageable safety margins."
            )
        else:
            liabilities = []
            if "alert" in str(ames).lower() or "mutagenic" in str(ames).lower():
                liabilities.append("Ames mutagenicity alert")
            if "high" in str(herg).lower():
                liabilities.append("hERG cardiotoxicity risk")
            liability_str = f" ({', '.join(liabilities)})" if liabilities else ""
            explanations.append(
                f"ADMET screening flagged notable preclinical safety liabilities{liability_str} requiring structural optimization."
            )

    # 4. Drug-likeness & Physicochemical Profile
    if dl:
        violations = dl.raw_value.get("lipinski_violations", 0) if isinstance(dl.raw_value, dict) else 0
        qed = dl.raw_value.get("qed") if isinstance(dl.raw_value, dict) else None
        qed_txt = f" (QED = {qed:.2f})" if qed is not None else ""
        if dl.normalized_score >= 80.0:
            explanations.append(
                f"Physicochemical properties adhere strictly to Lipinski and Veber criteria{qed_txt}, supporting high drug-likeness."
            )
        elif violations > 0:
            explanations.append(
                f"Compound exhibits {violations} Rule-of-Five violation(s){qed_txt}, which may influence pharmacokinetic distribution."
            )

    # 5. Liabilities / Penalties or Confidence Summary
    if penalties:
        penalty_reasons = [p.category for p in penalties]
        explanations.append(
            f"Final score reflects safety penalty deductions for: {', '.join(penalty_reasons)}."
        )
    else:
        conf_pct = round(confidence * 100)
        explanations.append(
            f"Multi-modal evidentiary confidence is assessed at {conf_pct}% based on verified computational signals and target annotation."
        )

    return explanations[:5]

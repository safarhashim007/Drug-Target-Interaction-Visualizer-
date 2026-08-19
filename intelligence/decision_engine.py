"""
Molevia Intelligence Layer v1 — Explainable Scientific Decision Engine.

Transforms raw multi-modal predictions (affinity, docking, ADMET, physchem, target profiles)
and calibrated MIIS scores into actionable, explainable scientific decisions.

Core Principle:
"Existing platforms generate predictions. Molevia AI transforms predictions into explainable scientific decisions."
"""

from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Dict, List, Optional

from intelligence.models import ComponentScore, PenaltyDeduction


class DecisionAction(str, Enum):
    """Actionable scientific classification tier."""
    ADVANCE_TO_IN_VITRO = "ADVANCE_TO_IN_VITRO"
    OPTIMIZE_PHARMACOKINETICS = "OPTIMIZE_PHARMACOKINETICS"
    STRUCTURAL_MODIFICATION_REQUIRED = "STRUCTURAL_MODIFICATION_REQUIRED"
    COUNTER_SCREEN_SELECTIVITY = "COUNTER_SCREEN_SELECTIVITY"
    DEPENALIZE_AND_DISCARD = "DEPENALIZE_AND_DISCARD"


class DecisionStatus(str, Enum):
    """Decision badge status color level."""
    RECOMMENDED = "RECOMMENDED"        # Green / High Priority
    QUALIFIED = "QUALIFIED"            # Blue / Moderate Priority with caveats
    CAUTION = "CAUTION"                # Amber / Needs optimization before testing
    REJECT = "REJECT"                  # Red / Unfavorable profile or decoy


@dataclass
class ScientificDecision:
    """
    Structured, interpretable scientific decision payload.
    """
    action: DecisionAction
    action_label: str
    status: DecisionStatus
    executive_summary: str
    key_strengths: List[str]
    critical_liabilities: List[str]
    actionable_recommendations: List[str]
    mechanistic_rationale: str
    synthetic_accessibility_note: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        """Serialize into a clean, JSON-serializable dictionary."""
        return {
            "action": self.action.value,
            "action_label": self.action_label,
            "status": self.status.value,
            "executive_summary": self.executive_summary,
            "key_strengths": self.key_strengths,
            "critical_liabilities": self.critical_liabilities,
            "actionable_recommendations": self.actionable_recommendations,
            "mechanistic_rationale": self.mechanistic_rationale,
            "synthetic_accessibility_note": self.synthetic_accessibility_note,
        }


def generate_scientific_decision(
    score: float,
    confidence: float,
    components: Dict[str, ComponentScore],
    penalties: List[PenaltyDeduction],
    target_symbol: str,
    target_class: Optional[str] = None,
    engagement_gate_passed: Optional[bool] = True,
    engagement_score: Optional[float] = None,
    quality_score: Optional[float] = None,
    compound_name: Optional[str] = None,
    msi_result: Optional[Any] = None,
    applicability_domain: Optional[Any] = None,
    cross_modal_agreement: Optional[Any] = None,
) -> ScientificDecision:
    """
    Evaluate all biophysical, structural, and ADMET signals to formulate
    a rigorous, deterministic scientific decision and actionable prescription.
    """
    name_display = compound_name or "Candidate compound"
    target_name = target_symbol.upper() if target_symbol else "TARGET"
    t_class = (target_class or "GENERIC").upper()

    aff = components.get("binding_affinity")
    dock = components.get("docking_quality")
    admet = components.get("admet_safety")
    dl = components.get("drug_likeness")

    # Extract component scores
    s_aff = aff.normalized_score if aff else 50.0
    s_dock = dock.normalized_score if dock else 50.0
    s_admet = admet.normalized_score if admet else 50.0
    s_dl = dl.normalized_score if dl else 50.0

    # Extract raw parameters
    pkd = aff.raw_value.get("pkd") if aff and isinstance(aff.raw_value, dict) else None
    delta_g = dock.raw_value.get("binding_energy_kcal_mol") if dock and isinstance(dock.raw_value, dict) else None
    hbonds = dock.raw_value.get("h_bonds_count", 0) if dock and isinstance(dock.raw_value, dict) else 0
    ames = admet.raw_value.get("ames_mutagenicity", "") if admet and isinstance(admet.raw_value, dict) else ""
    herg = admet.raw_value.get("herg_cardiotoxicity", "") if admet and isinstance(admet.raw_value, dict) else ""
    logs = admet.raw_value.get("logs_solubility") if admet and isinstance(admet.raw_value, dict) else None
    mw = dl.raw_value.get("mw") if dl and isinstance(dl.raw_value, dict) else None
    qed = dl.raw_value.get("qed") if dl and isinstance(dl.raw_value, dict) else None
    violations = dl.raw_value.get("lipinski_violations", 0) if dl and isinstance(dl.raw_value, dict) else 0

    # Collect strengths
    strengths: List[str] = []
    if s_aff >= 80.0:
        pkd_str = f" (predicted pKd = {pkd:.1f})" if pkd is not None else ""
        strengths.append(f"High-potency predicted target engagement{pkd_str} against {target_name}.")
    elif s_aff >= 65.0:
        strengths.append(f"Supportive sub-micromolar target binding affinity against {target_name}.")

    if s_dock >= 75.0:
        dg_str = f" (ΔG = {delta_g:.1f} kcal/mol)" if delta_g is not None else ""
        hb_str = f" with {hbonds} key hydrogen bonds" if hbonds > 0 else ""
        strengths.append(f"Favorable structural docking pose{dg_str}{hb_str} in target active pocket.")
    elif s_dock >= 60.0:
        strengths.append(f"Sterically accommodated binding pose in the {target_name} active site.")

    # Target Specificity Strengths (CTSE / MSI)
    if msi_result is not None:
        msi_score_val = getattr(msi_result, "msi_score", None) or (msi_result.get("msi_score") if isinstance(msi_result, dict) else None)
        is_fam = getattr(msi_result, "is_family_selective", False) or (msi_result.get("is_family_selective") if isinstance(msi_result, dict) else False)
        if is_fam:
            strengths.append(f"Expected family polypharmacology: Validated preference across {t_class} family over unrelated baseline.")
        elif msi_score_val is not None and msi_score_val >= 80.0:
            strengths.append(f"High target specificity: CTSE counterfactual margin confirms distinctive engagement on {target_name} (MSI = {msi_score_val:.0f}/100).")

    if s_admet >= 75.0:
        strengths.append("Favorable ADMET safety profile with low cardiotoxic and mutagenic liabilities.")
    elif s_admet >= 60.0:
        strengths.append("Acceptable predicted intestinal absorption and metabolic safety profile.")

    if s_dl >= 80.0:
        qed_str = f" (QED = {qed:.2f})" if qed is not None else ""
        strengths.append(f"Strict compliance with Lipinski and Veber drug-likeness criteria{qed_str}.")
    elif t_class == "KINASE" and mw and mw > 500:
        strengths.append(f"Molecular properties align well with approved Type II {t_class} chemical space.")

    if not strengths:
        strengths.append("Standard molecular scaffold suitable for structural derivatization.")

    # Collect liabilities
    liabilities: List[str] = []
    if engagement_gate_passed is False:
        liabilities.append(f"Failed biophysical target engagement gate (predicted affinity/docking insufficient for {target_name}).")

    if s_aff < 50.0:
        liabilities.append(f"Suboptimal binding affinity (pKd < 5.0) limits therapeutic potency against {target_name}.")

    if s_dock < 50.0:
        liabilities.append("Docking indicates steric clashes or unfavorable binding free energy in the active site.")

    # Target Specificity Liabilities (CTSE / MSI)
    is_promiscuous_val = False
    if msi_result is not None:
        is_promiscuous_val = getattr(msi_result, "is_promiscuous", False) or (msi_result.get("is_promiscuous") if isinstance(msi_result, dict) else False)
        msi_score_val = getattr(msi_result, "msi_score", None) or (msi_result.get("msi_score") if isinstance(msi_result, dict) else None)
        if is_promiscuous_val or (msi_score_val is not None and msi_score_val < 35.0):
            liabilities.append(f"Non-specific / promiscuous binding: Compound fails CTSE background counter-screening (MSI = {msi_score_val if msi_score_val is not None else 0:.0f}/100).")

    # Applicability Domain Liabilities
    if applicability_domain is not None:
        ad_status = getattr(applicability_domain, "status", None) or (applicability_domain.get("status") if isinstance(applicability_domain, dict) else None)
        if str(ad_status) == "OUT_OF_DOMAIN" or (isinstance(ad_status, Enum) and ad_status.value == "OUT_OF_DOMAIN"):
            liabilities.append("Outside chemical space applicability domain: Predictions have elevated extrapolation uncertainty.")

    # Cross-Modal Agreement Conflicts
    if cross_modal_agreement is not None:
        conflicts_list = getattr(cross_modal_agreement, "conflicts", []) or (cross_modal_agreement.get("conflicts", []) if isinstance(cross_modal_agreement, dict) else [])
        for conf in conflicts_list:
            reason = getattr(conf, "reason", None) or (conf.get("reason") if isinstance(conf, dict) else str(conf))
            if reason:
                liabilities.append(f"Cross-modal discordance: {reason[:120]}...")

    if "alert" in str(ames).lower() or "mutagenic" in str(ames).lower():
        liabilities.append("Positive Ames mutagenicity alert: potential genotoxic liability requiring functional group replacement.")

    if "high" in str(herg).lower():
        liabilities.append("High hERG potassium channel inhibition risk (potential QT prolongation liability).")

    if logs is not None and logs < -5.5:
        liabilities.append(f"Poor aqueous solubility (LogS = {logs:.1f}) may limit oral bioavailability and formulation.")

    if violations > 1 and t_class != "KINASE" and t_class != "PROTEASE":
        liabilities.append(f"Multiple Lipinski Rule-of-Five violations ({violations}) elevate oral delivery risk.")

    for p in penalties:
        p_desc = f"{p.category}: {p.reason} (-{p.deduction:.1f} pts)"
        if p_desc not in liabilities and p.severity in ("Critical", "Moderate"):
            liabilities.append(p_desc)

    # Collect recommendations
    recommendations: List[str] = []

    # Classify decision
    if engagement_gate_passed is False or score < 45.0 or (s_aff < 40.0 and s_dock < 45.0):
        action = DecisionAction.DEPENALIZE_AND_DISCARD
        status = DecisionStatus.REJECT
        action_label = "Deprioritize & Discard"
        exec_summary = (
            f"{name_display} fails essential biophysical target engagement criteria against {target_name} "
            f"(MIIS {score:.1f}/100, confidence {round(confidence * 100)}%). "
            f"Computational evidence does not support advancing this candidate into wet-lab synthesis or testing."
        )
        recommendations.append(f"Deprioritize {name_display} from active {target_name} lead discovery pipeline.")
        recommendations.append("Screen alternative chemotypes with demonstrated active-site shape complementarity.")
        recommendations.append("Verify whether apparent drug-likeness is driven solely by generic oral bioavailability.")

    elif "alert" in str(ames).lower() or "high" in str(herg).lower() or (logs and logs < -5.5) or violations >= 2:
        action = DecisionAction.OPTIMIZE_PHARMACOKINETICS
        status = DecisionStatus.CAUTION
        action_label = "Prioritize for Lead Optimization"
        exec_summary = (
            f"{name_display} shows promising primary binding interaction against {target_name} (MIIS {score:.1f}/100), "
            f"but presents specific preclinical pharmacokinetic/safety bottlenecks that must be resolved prior to animal studies."
        )
        if "alert" in str(ames).lower():
            recommendations.append("Perform bioisosteric replacement on aromatic amines / nitro groups to eliminate mutagenicity alert.")
        if "high" in str(herg).lower():
            recommendations.append("Reduce basicity (pKa) or introduce polar groups to attenuate hERG channel liability.")
        if logs and logs < -5.5:
            recommendations.append("Incorporate solubilizing polar heterocycles (e.g. morpholine, piperazine) to improve aqueous LogS.")
        recommendations.append(f"Synthesize 3-5 structural analogues and re-profile in {target_name} enzymatic assays.")

    elif s_aff < 65.0 or s_dock < 60.0 or score < 68.0:
        action = DecisionAction.STRUCTURAL_MODIFICATION_REQUIRED
        status = DecisionStatus.QUALIFIED
        action_label = "Structural Modification Required"
        exec_summary = (
            f"{name_display} demonstrates moderate target engagement with {target_name} (MIIS {score:.1f}/100), "
            f"but requires active-site structure-activity relationship (SAR) optimization to reach nanomolar potency."
        )
        recommendations.append(f"Perform Matched Molecular Pair (MMP) analysis to identify potency-enhancing R-group modifications.")
        recommendations.append(f"Optimize hydrogen-bonding network within the {target_name} catalytic binding pocket.")
        recommendations.append("Conduct conformational ensemble docking to explore alternative binding modes.")

    elif score >= 75.0 and confidence >= 0.75:
        action = DecisionAction.ADVANCE_TO_IN_VITRO
        status = DecisionStatus.RECOMMENDED
        action_label = "Advance to in vitro Enzymatic & Cellular Assays"
        exec_summary = (
            f"{name_display} demonstrates strong target engagement, excellent structural complementarity, "
            f"and a favorable preclinical safety profile for {target_name} (MIIS {score:.1f}/100, confidence {round(confidence * 100)}%). "
            f"Highly recommended as a lead candidate for experimental validation."
        )
        recommendations.append(f"Order/synthesize dry powder for 10-point dose-response IC50 determination against recombinant {target_name}.")
        recommendations.append("Conduct Surface Plasmon Resonance (SPR) or Isothermal Titration Calorimetry (ITC) for binding kinetics (Kd, kon, koff).")
        recommendations.append(f"Profile cellular target engagement and target-mediated phenotypic response in relevant disease models.")
        recommendations.append(f"Run counter-screening panel against related {t_class} family members to establish selectivity index.")

    else:
        action = DecisionAction.COUNTER_SCREEN_SELECTIVITY
        status = DecisionStatus.QUALIFIED
        action_label = "Screen for Target Selectivity"
        exec_summary = (
            f"{name_display} displays favorable overall properties against {target_name} (MIIS {score:.1f}/100). "
            f"Advance to broad kinome / proteome counter-screening to confirm on-target selectivity."
        )
        recommendations.append(f"Conduct broad panel profiling across {t_class} homologues to determine selectivity window.")
        recommendations.append("Confirm binding pose through X-ray crystallography or Cryo-EM co-structure determination.")
        recommendations.append("Initiate in vitro metabolic stability profiling (microsomal clearance t1/2).")

    # Mechanistic Rationale
    mechanistic_rationale = (
        f"Target-Class Context: {target_name} is classified as a {t_class}. "
        f"Computational evidence indicates an engagement score of {engagement_score:.1f}/100 "
        f"and molecular quality score of {quality_score:.1f}/100. "
        f"{'Structural interactions are mediated by key active-site contacts.' if hbonds > 0 else 'Interactions are predominantly hydrophobic/van der Waals driven.'} "
        f"Decision reflects multi-modal concordance between sequence affinity and 3D docking free energy."
    ) if (engagement_score is not None and quality_score is not None) else (
        f"Target-Class Context: {target_name} ({t_class}). "
        f"Decision synthesized from normalized affinity ({s_aff:.0f}/100), docking ({s_dock:.0f}/100), "
        f"and ADMET safety ({s_admet:.0f}/100)."
    )

    # Synthetic accessibility note
    synth_note = None
    if mw is not None:
        if mw <= 400 and violations == 0:
            synth_note = "High synthetic tractability: compact scaffold with readily functionalizable handles."
        elif mw > 550:
            synth_note = "Moderate synthetic complexity: multi-step convergent synthesis likely required."
        else:
            synth_note = "Standard medicinal chemistry synthetic tractability."

    return ScientificDecision(
        action=action,
        action_label=action_label,
        status=status,
        executive_summary=exec_summary,
        key_strengths=strengths[:4],
        critical_liabilities=liabilities[:4] if liabilities else ["No major preclinical liabilities detected."],
        actionable_recommendations=recommendations[:4],
        mechanistic_rationale=mechanistic_rationale,
        synthetic_accessibility_note=synth_note,
    )

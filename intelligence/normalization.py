"""
Input normalization layer for the Molevia Interaction Intelligence Score (MIIS).

Translates disparate, multi-scale computational outputs (pKd, kcal/mol, LogS, QED, etc.)
into standardized, bounded [0.0, 100.0] sub-scores with verifiable directional alignment.
"""

from typing import Any, Dict, Optional, Tuple

from ai.target_database import TARGET_DATABASE, get_target_info


def _clamp(value: float, min_val: float = 0.0, max_val: float = 100.0) -> float:
    """Clamp a numerical value strictly within [min_val, max_val]."""
    return max(min_val, min(max_val, float(value)))


def normalize_binding_affinity(
    affinity_data: Optional[Dict[str, Any]]
) -> Tuple[float, Dict[str, Any], str]:
    """
    Normalize predicted drug-target binding affinity into a [0.0, 100.0] score.

    Evaluates pKd/pKi (bioactive range 4.0 to 10.0) and binding probability.
    Higher affinity and higher binding probability yield a higher normalized score.

    Returns:
        Tuple of (normalized_score, raw_metadata, qualitative_status)
    """
    if not affinity_data:
        return 45.0, {"status": "Missing", "pkd": None, "probability": None}, "Inferred Baseline"

    # Extract prediction dict if nested
    pred = affinity_data.get("prediction", affinity_data)
    pkd = pred.get("affinity_score")
    if pkd is None:
        pkd = affinity_data.get("affinity_score", affinity_data.get("pkd"))

    prob = pred.get("binding_probability")
    if prob is None:
        prob = affinity_data.get("binding_probability", affinity_data.get("probability", 0.5))

    # 1. Normalize pKd on therapeutic bioactive scale [4.0, 10.0]
    # pKd 4.0 (~100 uM) -> 0, pKd 7.0 (~100 nM) -> 50, pKd >= 10.0 (<= 0.1 nM) -> 100
    if pkd is not None:
        pkd_val = float(pkd)
        pkd_norm = _clamp(((pkd_val - 4.0) / 6.0) * 100.0)
    else:
        pkd_val = None
        pkd_norm = float(prob) * 100.0

    # 2. Normalize probability [0.0, 1.0] -> [0.0, 100.0]
    prob_val = float(prob) if prob is not None else 0.5
    prob_norm = _clamp(prob_val * 100.0)

    # 3. Composite score (65% pKd, 35% probability)
    if pkd_val is not None:
        composite = (0.65 * pkd_norm) + (0.35 * prob_norm)
    else:
        composite = prob_norm

    normalized = _clamp(composite)

    # Qualitative status
    if normalized >= 85.0:
        status = "Potent Nanomolar Affinity"
    elif normalized >= 70.0:
        status = "Favorable Binding Affinity"
    elif normalized >= 50.0:
        status = "Moderate Micromolar Affinity"
    else:
        status = "Weak / Suboptimal Binding"

    raw_summary = {
        "pkd": pkd_val,
        "binding_probability": prob_val,
        "classification": pred.get("classification", "Inferred"),
    }
    return round(normalized, 2), raw_summary, status


def normalize_docking(
    docking_data: Optional[Dict[str, Any]]
) -> Tuple[float, Dict[str, Any], str]:
    """
    Normalize structure-based molecular docking into a [0.0, 100.0] score.

    Evaluates binding free energy delta_G in kcal/mol (where more negative is stronger)
    and rewards favorable non-covalent contact counts (H-bonds, hydrophobic contacts).

    Returns:
        Tuple of (normalized_score, raw_metadata, qualitative_status)
    """
    if not docking_data:
        return 50.0, {"status": "Missing", "binding_energy": None}, "Unevaluated"

    dock = docking_data.get("docking", docking_data)
    energy = dock.get("binding_energy")
    if energy is None:
        energy = dock.get("binding_affinity")
    if energy is None:
        energy = docking_data.get("binding_energy", docking_data.get("binding_affinity"))

    if energy is None:
        return 50.0, {"status": "Missing", "binding_energy": None}, "Unevaluated"

    energy_val = float(energy)

    # Standard Vina delta_G scale:
    # -12.0 kcal/mol or better -> 100
    # -8.0 kcal/mol -> 50
    # -4.0 kcal/mol or worse -> 0
    energy_norm = _clamp(((-energy_val - 4.0) / 8.0) * 100.0)

    # Check for non-covalent structural interactions bonus (up to +5)
    interactions = docking_data.get("interactions", {})
    hbonds = interactions.get("h_bonds", [])
    hydrophobic = interactions.get("hydrophobic_contacts", [])

    contact_bonus = 0.0
    if len(hbonds) >= 2:
        contact_bonus += 3.0
    elif len(hbonds) == 1:
        contact_bonus += 1.5

    if len(hydrophobic) >= 3:
        contact_bonus += 2.0
    elif len(hydrophobic) >= 1:
        contact_bonus += 1.0

    normalized = _clamp(energy_norm + contact_bonus)

    if energy_val <= -9.5:
        status = "Exceptional 3D Binding Pose"
    elif energy_val <= -7.5:
        status = "Strong Structural Fit"
    elif energy_val <= -6.0:
        status = "Moderate Docking Affinity"
    else:
        status = "Unfavorable Docking Energy"

    raw_summary = {
        "binding_energy_kcal_mol": energy_val,
        "engine": dock.get("engine", "AutoDock Vina"),
        "h_bonds_count": len(hbonds),
        "hydrophobic_count": len(hydrophobic),
    }
    return round(normalized, 2), raw_summary, status


def normalize_admet(
    admet_data: Optional[Dict[str, Any]]
) -> Tuple[float, Dict[str, Any], str]:
    """
    Normalize multi-parameter ADMET safety predictions into a [0.0, 100.0] score.

    Evaluates 5 critical drug safety dimensions:
    - Ames Mutagenicity (25 pts)
    - hERG Cardiotoxicity (25 pts)
    - Aqueous Solubility LogS (25 pts)
    - Human Intestinal Absorption (15 pts)
    - Oral Bioavailability (10 pts)

    Returns:
        Tuple of (normalized_score, raw_metadata, qualitative_status)
    """
    if not admet_data:
        return 50.0, {"status": "Missing"}, "Unevaluated"

    preds = admet_data.get("predictions", admet_data)
    total_score = 0.0

    # 1. Ames Mutagenicity (25 max)
    ames = preds.get("ames", {})
    ames_pred = str(ames.get("prediction", "")).lower()
    if "non" in ames_pred:
        total_score += 25.0
        ames_status = "Non-mutagenic"
    elif "mutagenic" in ames_pred:
        total_score += 0.0
        ames_status = "Mutagenic Alert"
    else:
        total_score += 18.0  # Moderate default if unpredicted
        ames_status = "Uncharacterized"

    # 2. hERG Cardiotoxicity (25 max)
    herg = preds.get("herg", {})
    herg_pred = str(herg.get("prediction", "")).lower()
    if "low" in herg_pred:
        total_score += 25.0
        herg_status = "Low Risk"
    elif "medium" in herg_pred or "moderate" in herg_pred:
        total_score += 12.5
        herg_status = "Moderate Risk"
    elif "high" in herg_pred:
        total_score += 0.0
        herg_status = "High Cardiotoxicity Risk"
    else:
        total_score += 18.0
        herg_status = "Uncharacterized"

    # 3. Aqueous Solubility LogS (25 max)
    sol = preds.get("solubility", {})
    logs = sol.get("logs")
    if logs is not None:
        logs_val = float(logs)
        if logs_val >= -3.0:
            total_score += 25.0
            sol_status = "Highly Soluble"
        elif logs_val >= -4.5:
            total_score += 20.0
            sol_status = "Soluble"
        elif logs_val >= -6.0:
            total_score += 12.0
            sol_status = "Moderately Soluble"
        else:
            total_score += 4.0
            sol_status = "Poorly Soluble"
    else:
        logs_val = None
        total_score += 16.0
        sol_status = "Inferred"

    # 4. Human Intestinal Absorption HIA (15 max)
    hia = preds.get("hia", {})
    hia_pred = str(hia.get("prediction", "")).lower()
    if "high" in hia_pred:
        total_score += 15.0
        hia_status = "High"
    elif "medium" in hia_pred or "moderate" in hia_pred:
        total_score += 9.0
        hia_status = "Moderate"
    elif "low" in hia_pred:
        total_score += 3.0
        hia_status = "Low"
    else:
        total_score += 10.0
        hia_status = "Inferred"

    # 5. Bioavailability Percentage (10 max)
    bio = preds.get("bioavailability", {})
    bio_pct = bio.get("percentage")
    if bio_pct is not None:
        total_score += _clamp((float(bio_pct) / 100.0) * 10.0, 0.0, 10.0)
    else:
        total_score += 7.0

    normalized = _clamp(total_score)

    if normalized >= 85.0:
        status = "Favorable ADMET Safety Profile"
    elif normalized >= 65.0:
        status = "Acceptable Pharmacokinetics"
    elif normalized >= 45.0:
        status = "Moderate Toxicity / PK Liabilities"
    else:
        status = "High Preclinical Safety Risk"

    raw_summary = {
        "solubility_logs": logs_val,
        "solubility_status": sol_status,
        "ames_mutagenicity": ames_status,
        "herg_cardiotoxicity": herg_status,
        "intestinal_absorption": hia_status,
        "bioavailability_pct": bio_pct,
    }
    return round(normalized, 2), raw_summary, status


def normalize_druglikeness(
    descriptors: Optional[Dict[str, Any]],
    druglikeness_eval: Optional[Dict[str, Any]] = None,
) -> Tuple[float, Dict[str, Any], str]:
    """
    Normalize physicochemical properties and medicinal chemistry filters into a [0.0, 100.0] score.

    Evaluates:
    - QED (Quantitative Estimate of Drug-likeness): 45 pts
    - Lipinski's Rule of Five compliance: 35 pts
    - Veber filter compliance (oral bioavailability): 10 pts
    - Ghose filter compliance: 10 pts

    Returns:
        Tuple of (normalized_score, raw_metadata, qualitative_status)
    """
    if not descriptors and not druglikeness_eval:
        return 50.0, {"status": "Missing"}, "Unevaluated"

    desc = descriptors or {}
    dl = druglikeness_eval or {}

    total_score = 0.0

    # 1. QED Score (0.0 to 1.0) -> (45 max)
    qed = dl.get("qed", desc.get("qed"))
    if qed is not None:
        qed_val = float(qed)
        total_score += _clamp(qed_val * 45.0, 0.0, 45.0)
    else:
        qed_val = 0.5
        total_score += 22.5

    # 2. Lipinski Rule of Five (35 max)
    lip = dl.get("lipinski", {})
    if isinstance(lip, dict) and "violations" in lip:
        violations = int(lip.get("violations", 0))
    else:
        # Calculate from raw descriptors
        violations = 0
        mw = float(desc.get("mw", 300.0))
        logp = float(desc.get("logp", 2.0))
        hbd = int(desc.get("hbd", 2))
        hba = int(desc.get("hba", 4))
        if mw > 500:
            violations += 1
        if logp > 5:
            violations += 1
        if hbd > 5:
            violations += 1
        if hba > 10:
            violations += 1

    if violations == 0:
        total_score += 35.0
    elif violations == 1:
        total_score += 25.0
    elif violations == 2:
        total_score += 12.0
    else:
        total_score += 0.0

    # 3. Veber Filter (10 max)
    veber = dl.get("veber", {})
    if isinstance(veber, dict) and "passes" in veber:
        veber_pass = bool(veber["passes"])
    else:
        rot = int(desc.get("rot_bonds", 3))
        tpsa = float(desc.get("tpsa", 60.0))
        veber_pass = rot <= 10 and tpsa <= 140.0

    if veber_pass:
        total_score += 10.0

    # 4. Ghose Filter (10 max)
    ghose = dl.get("ghose", {})
    if isinstance(ghose, dict) and "passes" in ghose:
        ghose_pass = bool(ghose["passes"])
    else:
        ghose_pass = violations <= 1

    if ghose_pass:
        total_score += 10.0

    normalized = _clamp(total_score)

    if normalized >= 85.0:
        status = "Optimal Drug-like Properties"
    elif normalized >= 70.0:
        status = "Drug-like Lead Candidate"
    elif normalized >= 50.0:
        status = "Moderate Drug-likeness"
    else:
        status = "Suboptimal Physicochemical Profile"

    raw_summary = {
        "qed": round(qed_val, 3),
        "lipinski_violations": violations,
        "veber_pass": veber_pass,
        "ghose_pass": ghose_pass,
        "mw": desc.get("mw"),
        "logp": desc.get("logp"),
        "tpsa": desc.get("tpsa"),
    }
    return round(normalized, 2), raw_summary, status


def normalize_target_confidence(
    target_data: Optional[Dict[str, Any]],
    target_symbol: str,
) -> Tuple[float, Dict[str, Any], str]:
    """
    Normalize target biological validity and curated evidence into a [0.0, 100.0] score.

    Evaluates:
    - Curated reference target in database (e.g. EGFR, COX2, HER2, TP53): 92.0
    - Target family classification and pathway annotation depth
    - Evidence score if supplied from knowledge graph or literature: up to 100.0

    Returns:
        Tuple of (normalized_score, raw_metadata, qualitative_status)
    """
    symbol_upper = (target_symbol or "EGFR").strip().upper()
    info = get_target_info(symbol_upper)

    if info:
        # Verified curated target in Molevia database
        base_score = 92.0
        family = info.get("family", "Validated Therapeutic Target")
        name = info.get("name", symbol_upper)
        status = "Curated High-Confidence Target"
        evidence_level = "High"
    elif target_data and ("fasta" in target_data or "sequence" in target_data):
        base_score = 78.0
        family = target_data.get("family", "Protein Target")
        name = target_data.get("name", symbol_upper)
        status = "Sequence-Validated Target"
        evidence_level = "Medium"
    else:
        base_score = 55.0
        family = "Uncharacterized Target"
        name = symbol_upper
        status = "Limited Target Evidence"
        evidence_level = "Low"

    # Add evidence score bonus if explicitly available
    if target_data and "evidence_score" in target_data:
        ev = float(target_data["evidence_score"])
        base_score = 0.5 * base_score + 0.5 * (ev * 100.0)

    normalized = _clamp(base_score)

    raw_summary = {
        "target_symbol": symbol_upper,
        "target_name": name,
        "target_family": family,
        "evidence_level": evidence_level,
    }
    return round(normalized, 2), raw_summary, status

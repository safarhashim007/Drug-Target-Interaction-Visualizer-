"""
Core scoring engine for the Molevia Interaction Intelligence Score (MIIS).

Combines normalized computational inputs, applies scientifically grounded risk penalties,
evaluates multi-modal confidence, and classifies candidate priority.

Version: MIIS-1.0
Methodology: Molevia AI Computational Prioritization Framework
"""

from datetime import datetime, timezone
from typing import Any, Dict, Optional, Tuple

from intelligence.confidence import calculate_confidence
from intelligence.explanations import generate_explanations
from intelligence.models import (
    CandidatePriority,
    ComponentScore,
    MIISScoreResult,
)
from intelligence.normalization import (
    normalize_admet,
    normalize_binding_affinity,
    normalize_docking,
    normalize_druglikeness,
    normalize_target_confidence,
)
from intelligence.penalties import evaluate_penalties

# ── Centralized Calibrated Component Weights (Total = 1.00) ───────────────
WEIGHT_BINDING_AFFINITY = 0.30
WEIGHT_DOCKING_QUALITY = 0.25
WEIGHT_ADMET_SAFETY = 0.20
WEIGHT_DRUG_LIKENESS = 0.15
WEIGHT_TARGET_CONFIDENCE = 0.10

# ── Version Identifier ───────────────────────────────────────────────────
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
) -> MIISScoreResult:
    """
    Compute complete Molevia Interaction Intelligence Score (MIIS) for a compound-target pair.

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

    Returns:
        MIISScoreResult dataclass instance containing final score, component breakdowns,
        penalties, confidence, priority classification, and deterministic explanations.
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
        weight=WEIGHT_BINDING_AFFINITY,
        weighted_contribution=round(norm_aff * WEIGHT_BINDING_AFFINITY, 2),
        status=status_aff,
        unit="pKd / Prob",
    )

    comp_docking = ComponentScore(
        name="Docking Quality",
        raw_value=raw_dock,
        normalized_score=norm_dock,
        weight=WEIGHT_DOCKING_QUALITY,
        weighted_contribution=round(norm_dock * WEIGHT_DOCKING_QUALITY, 2),
        status=status_dock,
        unit="kcal/mol",
    )

    comp_admet = ComponentScore(
        name="ADMET Safety",
        raw_value=raw_admet,
        normalized_score=norm_admet,
        weight=WEIGHT_ADMET_SAFETY,
        weighted_contribution=round(norm_admet * WEIGHT_ADMET_SAFETY, 2),
        status=status_admet,
        unit="Multi-parameter",
    )

    comp_druglikeness = ComponentScore(
        name="Drug-likeness",
        raw_value=raw_dl,
        normalized_score=norm_dl,
        weight=WEIGHT_DRUG_LIKENESS,
        weighted_contribution=round(norm_dl * WEIGHT_DRUG_LIKENESS, 2),
        status=status_dl,
        unit="QED / Ro5",
    )

    comp_target = ComponentScore(
        name="Target Confidence",
        raw_value=raw_tgt,
        normalized_score=norm_tgt,
        weight=WEIGHT_TARGET_CONFIDENCE,
        weighted_contribution=round(norm_tgt * WEIGHT_TARGET_CONFIDENCE, 2),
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

    # 4. Evaluate Scientifically Grounded Liabilities & Penalties
    penalties, total_deduction = evaluate_penalties(
        affinity_data or {},
        docking_data or {},
        admet_data or {},
        descriptors or {},
        druglikeness_eval or {},
    )

    # 5. Calculate Final Bounded Calibrated Score
    final_score = max(0.0, min(100.0, raw_score - total_deduction))

    # 6. Calculate Multi-Modal Confidence Score [0.0, 1.0]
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

    # 8. Synthesize Deterministic Scientific Explanations
    explanations = generate_explanations(
        components, penalties, final_score, confidence, target_symbol_clean
    )

    return MIISScoreResult(
        score=round(final_score, 2),
        raw_score=round(raw_score, 2),
        confidence=round(confidence, 3),
        priority=priority,
        priority_label=priority_label,
        version=MIIS_VERSION,
        components=components,
        penalties=penalties,
        total_penalty_deduction=round(total_deduction, 2),
        explanations=explanations,
        compound_smiles=compound_smiles,
        compound_name=compound_name,
        target_symbol=target_symbol_clean,
        timestamp=datetime.now(timezone.utc).isoformat(),
    )

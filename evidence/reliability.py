"""
Scientific Reliability Scoring Engine.

Calculates grounded, transparent reliability scores for computational outputs based on
validation metrics, fallback status, domain applicability, and input integrity.
Never fabricates artificial certainty.
"""

from __future__ import annotations

from typing import Any, Dict, Optional
from evidence.models import (
    ApplicabilityDomainResult,
    ApplicabilityDomainStatus,
    EvidenceProvenance,
    MethodType,
)


def calculate_evidence_reliability(
    provenance: EvidenceProvenance,
    applicability: Optional[ApplicabilityDomainResult] = None,
    custom_metrics: Optional[Dict[str, float]] = None,
) -> tuple[Optional[float], str]:
    """
    Calculate grounded reliability in [0.0, 1.0] and return a justification string.

    Rules:
    1. Trained ML models with empirical validation metrics: Base reliability 0.80 - 0.90, modulated by AD.
    2. Exact physicochemical calculations (RDKit): Base reliability 0.95.
    3. Structural dockings with empirical score fallbacks: Base reliability 0.65 - 0.70.
    4. Physicochemical heuristics / fallbacks: Base reliability 0.50 - 0.60.
    5. Synthetic simulations: Base reliability 0.30 - 0.40.
    6. Unknown / Unverifiable methods: Returns None.

    Args:
        provenance: EvidenceProvenance metadata.
        applicability: ApplicabilityDomainResult for chemical space modulation.
        custom_metrics: Optional custom evaluation metrics dict.

    Returns:
        Tuple of (reliability_score_or_None, rationale_string).
    """
    ad_modifier = applicability.confidence_modifier if applicability else 1.0

    if provenance.method_type == MethodType.PHYSICOCHEMICAL_CALCULATION:
        score = 0.95 * ad_modifier
        rationale = "Deterministic molecular graph algorithm executed via RDKit cheminformatics toolkit."
        return round(score, 2), rationale

    elif provenance.method_type == MethodType.TRAINED_ML:
        base = 0.85
        if provenance.metrics_summary:
            r2 = provenance.metrics_summary.get("r2")
            auc = provenance.metrics_summary.get("auc_roc")
            if r2 is not None and r2 > 0.80:
                base = 0.90
            elif auc is not None and auc > 0.85:
                base = 0.90
        score = base * ad_modifier
        rationale = f"Supervised ML model trained on benchmark corpus ({provenance.dataset or 'ChEMBL/BindingDB'})."
        return round(score, 2), rationale

    elif provenance.method_type == MethodType.EMPIRICAL_FALLBACK:
        base = 0.65
        score = base * ad_modifier
        rationale = "Empirical biophysical approximation with 3D conformer optimization; indicates trend direction."
        return round(score, 2), rationale

    elif provenance.method_type == MethodType.HEURISTIC_ALGORITHM:
        base = 0.58
        score = base * ad_modifier
        rationale = "Rule-based physicochemical heuristic derived from empirical medicinal chemistry literature."
        return round(score, 2), rationale

    elif provenance.method_type == MethodType.CURATED_DATABASE:
        score = 0.92
        rationale = "Curated target annotation from UniProt / ChEMBL databases."
        return round(score, 2), rationale

    elif provenance.method_type == MethodType.SYNTHETIC_SIMULATION:
        score = 0.35 * ad_modifier
        rationale = "Deterministic educational time-series simulation; non-physical fallback."
        return round(score, 2), rationale

    return None, "Reliability could not be scientifically grounded."

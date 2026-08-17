"""
Multi-modal evidence confidence calculation layer for Molevia AI.

Evaluates evidence completeness, cross-modality signal concordance,
and model certainty to generate a bounded [0.0, 1.0] confidence score.
"""

from typing import Any, Dict


def calculate_confidence(
    affinity_data: Dict[str, Any],
    docking_data: Dict[str, Any],
    admet_data: Dict[str, Any],
    descriptors: Dict[str, Any],
    target_data: Dict[str, Any],
    norm_affinity: float,
    norm_docking: float,
) -> float:
    """
    Compute overall scientific confidence in the candidate prediction.

    Evaluates:
    - 1. Modality Completeness (up to 0.40): Fraction of 5 modalities evaluated with real data.
    - 2. Cross-Modal Concordance (up to 0.25): Agreement between sequence-based affinity and 3D structural docking.
    - 3. Predictor ML Reliability (up to 0.25): Average certainty scores reported by individual underlying models.
    - 4. Target Evidence Depth (up to 0.10): Curated target database entry vs uncharacterized sequence.

    Returns:
        float confidence score bounded strictly between [0.0, 1.0].
    """
    # ── 1. Modality Completeness (Weight: 0.40) ───────────────────────────
    present_modalities = 0
    total_modalities = 5

    if affinity_data and ("prediction" in affinity_data or "affinity_score" in affinity_data):
        present_modalities += 1

    if docking_data and ("docking" in docking_data or "binding_energy" in docking_data):
        present_modalities += 1

    if admet_data and ("predictions" in admet_data or "solubility" in admet_data):
        present_modalities += 1

    if descriptors and "mw" in descriptors:
        present_modalities += 1

    if target_data and ("symbol" in target_data or "target_symbol" in target_data or "name" in target_data):
        present_modalities += 1

    completeness_score = (present_modalities / total_modalities) * 0.40

    # ── 2. Cross-Modal Signal Concordance (Weight: 0.25) ───────────────────
    # If both affinity and docking are present, evaluate their alignment
    has_both_interaction_signals = (
        affinity_data and docking_data and
        ("affinity_score" in affinity_data.get("prediction", affinity_data)) and
        ("binding_energy" in docking_data.get("docking", docking_data))
    )

    if has_both_interaction_signals:
        diff = abs(norm_affinity - norm_docking)
        if diff <= 20.0:
            # High multi-modal agreement (e.g. both predict potent or both predict moderate)
            concordance_score = 0.25
        elif diff <= 40.0:
            # Moderate agreement
            concordance_score = 0.18
        else:
            # Divergent signals (e.g. sequence model predicts binding but docking shows steric clash)
            concordance_score = 0.08
    else:
        # Single interaction modality available
        concordance_score = 0.14

    # ── 3. Model Certainty Metric (Weight: 0.25) ───────────────────────────
    model_confidences = []

    # Affinity model confidence
    pred_aff = affinity_data.get("prediction", affinity_data) if affinity_data else {}
    if "confidence" in pred_aff:
        model_confidences.append(float(pred_aff["confidence"]))

    # Docking engine confidence
    pred_dock = docking_data.get("docking", docking_data) if docking_data else {}
    if "confidence" in pred_dock:
        model_confidences.append(float(pred_dock["confidence"]))

    # ADMET individual model confidences
    preds_admet = admet_data.get("predictions", admet_data) if admet_data else {}
    for prop in ("solubility", "bbb", "ames", "herg"):
        val = preds_admet.get(prop, {})
        if isinstance(val, dict) and "confidence" in val:
            model_confidences.append(float(val["confidence"]))

    if model_confidences:
        avg_model_conf = sum(model_confidences) / len(model_confidences)
        reliability_score = avg_model_conf * 0.25
    else:
        reliability_score = 0.18

    # ── 4. Target Evidence Depth (Weight: 0.10) ───────────────────────────
    target_evidence = target_data.get("evidence_level", "Medium") if target_data else "Medium"
    if target_evidence == "High":
        target_score = 0.10
    elif target_evidence == "Medium":
        target_score = 0.07
    else:
        target_score = 0.04

    # Total Multi-Modal Confidence
    raw_confidence = completeness_score + concordance_score + reliability_score + target_score
    return round(max(0.10, min(0.99, raw_confidence)), 3)

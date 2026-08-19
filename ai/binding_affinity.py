"""
Drug-Target Binding Affinity Prediction Engine.

Predicts small-molecule binding affinity ($pK_d / pK_i$) and binding probability against
biological target proteins. Supports trained DeepDTA, GraphDTA, MolTrans, ChemBERTa,
and GNN model artifacts with a chemically-grounded fallback predictor.
"""

import time
from typing import Any, Dict, TypedDict

import numpy as np

from ai.interaction_features import extract_interaction_features
from ai.model_loader import get_model
from ai.protein import analyze_protein, parse_fasta
from services.descriptor_service import calculate_descriptors, parse_smiles
from utils.logger import get_logger, log_structured
from utils.metrics import PREDICTION_LATENCY
from utils.profiler import profile_function

logger = get_logger(__name__)


class AffinityPredictionResult(TypedDict):
    binding_probability: float
    affinity_score: float
    classification: str
    confidence: float
    method: str
    is_fallback: bool
    limitations: str


@profile_function(operation="predict_binding_affinity")
def predict_binding_affinity(smiles: str, target_fasta: str) -> Dict[str, Any]:
    """
    Predict binding affinity score ($pK_d$), probability, and classification for a drug-target pair.

    Args:
        smiles: Validated SMILES representation of the small molecule.
        target_fasta: FASTA sequence string or raw amino acid sequence of the target protein.

    Returns:
        Dict containing protein, molecule, interaction, prediction, and summary.
    """
    t0 = time.time()

    # 1. Parse & Analyze Inputs
    mol = parse_smiles(smiles)
    _, sequence = parse_fasta(target_fasta)
    protein_info = analyze_protein(sequence)
    descriptors = calculate_descriptors(mol)

    # 2. Extract Interaction Feature Vector
    interaction_vec = extract_interaction_features(mol, sequence)

    # 3. Model Inference or Fallback Predictor
    model = get_model("binding_affinity")
    is_fallback = model is None
    if model is not None:
        try:
            feats = interaction_vec.reshape(1, -1)
            raw_score = float(model.predict(feats)[0])
            affinity_score = round(max(0.0, min(14.0, raw_score)), 2)

            if hasattr(model, "predict_proba"):
                prob = round(float(model.predict_proba(feats)[0][1]), 2)
            else:
                prob = round(min(0.99, max(0.01, affinity_score / 10.0)), 2)

            confidence = 0.91
            PREDICTION_LATENCY.labels(property="binding_affinity").observe(time.time() - t0)
        except Exception as e:
            logger.warning(f"Binding affinity ML model inference failed, using fallback: {e}")
            affinity_score, prob, confidence = _compute_placeholder_affinity(
                descriptors, protein_info, interaction_vec
            )
            is_fallback = True
    else:
        affinity_score, prob, confidence = _compute_placeholder_affinity(
            descriptors, protein_info, interaction_vec
        )
        PREDICTION_LATENCY.labels(property="binding_affinity").observe(time.time() - t0)

    # 4. Binding Classification
    classification = classify_affinity(affinity_score)

    prediction_payload: AffinityPredictionResult = {
        "binding_probability": prob,
        "affinity_score": affinity_score,
        "classification": classification,
        "confidence": confidence,
        "method": "Descriptor and global protein-composition screening heuristic" if is_fallback else "Loaded binding-affinity model",
        "is_fallback": is_fallback,
        "limitations": (
            "Exploratory screening signal only; it is not an experimentally calibrated binding affinity, "
            "a docking result, or evidence of target engagement."
            if is_fallback
            else "Model-specific validation and applicability details must be reviewed before interpretation."
        ),
    }

    # 5. Physicochemical Interaction Compatibility
    logp = float(descriptors["logp"])
    gravy = float(protein_info["hydrophobicity"])
    pocket_hydrophobic_match = bool((logp > 1.5 and gravy > 0.0) or (logp <= 1.5 and gravy <= 0.0))
    compatibility_score = round(float(min(1.0, max(0.1, prob * 0.9 + 0.1))), 2)

    interaction_info = {
        "compatibility_score": compatibility_score,
        "pocket_hydrophobicity_match": pocket_hydrophobic_match,
    }

    molecule_info = {
        "smiles": smiles,
        "mw": descriptors["mw"],
        "logp": descriptors["logp"],
        "hbd": descriptors["hbd"],
        "hba": descriptors["hba"],
    }

    # 6. Generate Deterministic Scientific Summary
    summary = generate_affinity_summary(
        protein_info, molecule_info, prediction_payload, interaction_info
    )

    result: Dict[str, Any] = {
        "protein": protein_info,
        "molecule": molecule_info,
        "interaction": interaction_info,
        "prediction": prediction_payload,
        "summary": summary,
    }

    log_structured(
        logger,
        20,
        "Binding affinity prediction complete",
        classification=classification,
        affinity_score=affinity_score,
        prob=prob,
    )
    return result


def classify_affinity(score: float) -> str:
    """
    Classify logarithmic binding affinity score ($pK_d / pK_i$).

    Thresholds:
    - Score >= 8.0 ($K_d <= 10 nM$): Strong Binder
    - 6.5 <= Score < 8.0 ($10 nM < K_d <= 300 nM$): Moderate Binder
    - 5.0 <= Score < 6.5 ($300 nM < K_d <= 10 uM$): Weak Binder
    - Score < 5.0 ($K_d > 10 uM$): Non Binder
    """
    if score >= 8.0:
        return "Strong Binder"
    elif score >= 6.5:
        return "Moderate Binder"
    elif score >= 5.0:
        return "Weak Binder"
    else:
        return "Non Binder"


def _compute_placeholder_affinity(
    descriptors: Dict[str, Any], protein_info: Dict[str, Any], interaction_vec: np.ndarray
) -> tuple[float, float, float]:
    """Compute chemically-grounded DeepDTA / GraphDTA placeholder binding metrics."""
    logp = float(descriptors["logp"])
    mw = float(descriptors["mw"])
    hbd = int(descriptors["hbd"])
    hba = int(descriptors["hba"])
    rot = int(descriptors["rot_bonds"])
    aromatic_rings = int(descriptors.get("aromatic_rings", 1))

    gravy = float(protein_info["hydrophobicity"])
    aromaticity = float(protein_info["aromaticity"])
    p_length = float(protein_info["length"])

    # Base affinity score ($pK_d$) starting point
    base_score = 6.2

    # Hydrophobic interaction contribution
    if (logp > 2.0 and gravy > 0.0) or (1.0 <= logp <= 4.0 and -0.5 <= gravy <= 0.5):
        base_score += 1.3

    # Aromatic pi-pi stacking complementarity
    if aromatic_rings >= 1 and aromaticity > 0.07:
        base_score += 0.9

    # Hydrogen bonding complementarity
    if 2 <= (hbd + hba) <= 8:
        base_score += 0.6

    # Conformational flexibility penalty
    if rot > 8:
        base_score -= 0.7

    # Size appropriateness
    if 250 <= mw <= 550 and p_length >= 100:
        base_score += 0.5

    affinity_score = round(max(3.0, min(10.5, base_score)), 1)
    binding_prob = round(min(0.98, max(0.05, 1.0 / (1.0 + np.exp(-(affinity_score - 6.0))))), 2)
    confidence = 0.91 if binding_prob > 0.7 or binding_prob < 0.3 else 0.85

    return affinity_score, binding_prob, confidence


@profile_function(operation="generate_affinity_summary")
def generate_affinity_summary(
    protein_info: Dict[str, Any],
    molecule_info: Dict[str, Any],
    prediction: AffinityPredictionResult,
    interaction: Dict[str, Any],
) -> str:
    """Generate a factual, evidence-based scientific binding summary."""
    sentences: list[str] = []

    header = protein_info.get("header", "target protein")
    classification = prediction.get("classification", "Moderate Binder")
    score = prediction.get("affinity_score", 7.0)
    prob = int(round(prediction.get("binding_probability", 0.8) * 100))
    conf = int(round(prediction.get("confidence", 0.9) * 100))
    match_hydrophobic = interaction.get("pocket_hydrophobicity_match", True)

    if classification in ("Strong Binder", "Moderate Binder"):
        sentences.append(
            f"The screening heuristic produced a {classification.lower()} signal for {header} "
            f"(score: {score}, relative signal: {prob}%)."
        )
    else:
        sentences.append(
            f"The screening heuristic produced a {classification.lower()} signal for {header} "
            f"(score: {score}, relative signal: {prob}%)."
        )

    if match_hydrophobic:
        sentences.append(
            "Physicochemical profiling indicates favorable hydrophobic alignment and complementary polar contact interactions."
        )
    else:
        sentences.append(
            "Sub-optimal hydrophobic pocket alignment suggests potential steric or polar mismatching."
        )

    sentences.append(
        f"This is an exploratory descriptor-based signal (displayed certainty: {conf}%), not a validated affinity measurement."
    )
    return " ".join(sentences)

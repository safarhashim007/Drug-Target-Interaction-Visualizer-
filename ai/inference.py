"""
Unified ADMET Machine Learning Inference Engine.

Integrates feature engineering, model loading, property prediction,
and deterministic scientific risk summary generation.
"""

from typing import Any, Dict

from ai.admet import (
    ADMETPredictions,
    generate_admet_summary,
    predict_ames,
    predict_bbb,
    predict_bioavailability,
    predict_herg,
    predict_hia,
    predict_solubility,
)
from ai.feature_engineering import extract_features
from ai.model_loader import get_model_metadata
from ai.preprocessing import preprocess_feature_vector
from services.descriptor_service import parse_smiles
from utils.logger import get_logger, log_structured
from utils.profiler import profile_function

logger = get_logger(__name__)


def _build_admet_provenance() -> Dict[str, Any]:
    """Expose artifact origin and validation limits with every ADMET result."""
    artifact_names = ("solubility", "bbb", "hia", "ames", "herg", "bioavailability")
    artifacts: Dict[str, Dict[str, Any]] = {}
    for name in artifact_names:
        metadata = get_model_metadata(name)
        if metadata is None:
            artifacts[name] = {
                "artifact_loaded": False,
                "method": "Rule or structural-alert screen",
                "data_origin": "No model artifact bundled",
                "validation_status": "Not externally validated",
            }
        else:
            artifacts[name] = {
                "artifact_loaded": True,
                "method": metadata.algorithm,
                "data_origin": metadata.data_origin,
                "validation_status": metadata.validation_status,
            }

    return {
        "status": "exploratory_nonvalidated",
        "artifacts": artifacts,
        "limitations": [
            "Bundled solubility and BBB artifacts were trained on synthetic, rule-derived data; they are not MoleculeNet-trained models.",
            "All other endpoints use transparent rules or structural alerts because no trained artifact is bundled.",
            "Displayed confidence values are internal heuristic scores, not calibrated uncertainty or safety evidence.",
        ],
    }


@profile_function(operation="predict_admet")
def predict_admet(smiles: str) -> Dict[str, Any]:
    """
    Run unified ADMET property prediction pipeline on a SMILES string.

    Args:
        smiles: Validated SMILES representation of a molecule.

    Returns:
        Dict payload containing 'predictions' and 'summary'.
    """
    mol = parse_smiles(smiles)
    raw_features = extract_features(mol)
    preprocessed_features = preprocess_feature_vector(raw_features)

    sol = predict_solubility(mol, preprocessed_features)
    bbb = predict_bbb(mol, preprocessed_features)
    hia = predict_hia(mol, preprocessed_features)
    ames = predict_ames(mol, preprocessed_features)
    herg = predict_herg(mol, preprocessed_features)
    bio = predict_bioavailability(mol, preprocessed_features)

    predictions: ADMETPredictions = {
        "solubility": sol,
        "bbb": bbb,
        "hia": hia,
        "ames": ames,
        "herg": herg,
        "bioavailability": bio,
    }

    summary = generate_admet_summary(predictions)

    result: Dict[str, Any] = {
        "predictions": predictions,
        "summary": summary,
        "provenance": _build_admet_provenance(),
    }

    log_structured(
        logger,
        20,
        "ADMET prediction complete",
        smiles_len=len(smiles),
        hia=hia["prediction"],
        bbb=bbb["prediction"],
        sol_logs=sol["logs"],
    )
    return result


def predict_binding_affinity(smiles: str, target: str) -> Dict[str, Any]:
    """Backward compatibility stub for future binding affinity model integration."""
    raise NotImplementedError("Drug-target binding affinity model will be integrated in v3.2.")

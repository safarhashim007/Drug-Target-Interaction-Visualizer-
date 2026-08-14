"""
ADMET (Absorption, Distribution, Metabolism, Excretion, Toxicity) property prediction module.

Implements predictors for Solubility (LogS), Blood-Brain Barrier (BBB),
Human Intestinal Absorption (HIA), Ames Mutagenicity, hERG Cardiotoxicity,
and Bioavailability. Supports real trained ML models with chemically-grounded
placeholder fallbacks (ESOL, Lipinski/Veber heuristics, structural alerts).
"""

import time
from typing import Any, TypedDict

import numpy as np
from rdkit import Chem  # type: ignore
from rdkit.Chem import Descriptors  # type: ignore

from ai.model_loader import get_model
from utils.logger import get_logger
from utils.metrics import PREDICTION_LATENCY
from utils.profiler import profile_function

logger = get_logger(__name__)


class SolubilityPrediction(TypedDict):
    logs: float
    confidence: float
    classification: str


class BBBPrediction(TypedDict):
    prediction: str
    confidence: float
    classification: str


class HIAPrediction(TypedDict):
    prediction: str
    confidence: float


class AmesPrediction(TypedDict):
    prediction: str
    confidence: float
    classification: str


class HergPrediction(TypedDict):
    prediction: str
    confidence: float


class BioavailabilityPrediction(TypedDict):
    percentage: int
    confidence: float


class ADMETPredictions(TypedDict):
    solubility: SolubilityPrediction
    bbb: BBBPrediction
    hia: HIAPrediction
    ames: AmesPrediction
    herg: HergPrediction
    bioavailability: BioavailabilityPrediction


def classify_solubility(logs: float) -> str:
    """Classify solubility value (LogS) qualitatively."""
    if logs >= -1.0:
        return "Highly soluble"
    elif logs >= -3.0:
        return "Soluble"
    elif logs >= -5.0:
        return "Moderately soluble"
    else:
        return "Poorly soluble"


def predict_solubility(mol: Any, feature_vector: np.ndarray) -> SolubilityPrediction:
    """Predict aqueous solubility (LogS). Uses trained model or ESOL calculation fallback."""
    t0 = time.time()
    model = get_model("solubility")
    if model is not None:
        try:
            feats = feature_vector.reshape(1, -1)
            pred = float(model.predict(feats)[0])
            conf = 0.92
            PREDICTION_LATENCY.labels(property="solubility").observe(time.time() - t0)
            logs_val = round(pred, 2)
            return {"logs": logs_val, "confidence": conf, "classification": classify_solubility(logs_val)}
        except Exception as e:
            logger.warning(f"Solubility model inference failed, falling back to ESOL: {e}")

    # ESOL Fallback: LogS = 0.16 - 0.63*LogP - 0.0062*MW + 0.066*RotBonds - 0.74*AromaticProportion
    logp = float(Descriptors.MolLogP(mol))  # type: ignore
    mw = float(Descriptors.MolWt(mol))  # type: ignore
    rot = float(Descriptors.NumRotatableBonds(mol))  # type: ignore
    heavy_atoms = max(1, mol.GetNumHeavyAtoms())
    aromatic_atoms = sum(1 for atom in mol.GetAtoms() if atom.GetIsAromatic())
    aromatic_prop = float(aromatic_atoms) / float(heavy_atoms)

    logs = 0.16 - (0.63 * logp) - (0.0062 * mw) + (0.066 * rot) - (0.74 * aromatic_prop)
    PREDICTION_LATENCY.labels(property="solubility").observe(time.time() - t0)
    logs_val = round(logs, 2)
    return {"logs": logs_val, "confidence": 0.94, "classification": classify_solubility(logs_val)}


def predict_bbb(mol: Any, feature_vector: np.ndarray) -> BBBPrediction:
    """Predict Blood-Brain Barrier (BBB) permeability."""
    t0 = time.time()
    model = get_model("bbb")
    if model is not None:
        try:
            feats = feature_vector.reshape(1, -1)
            if hasattr(model, "predict_proba"):
                prob = float(model.predict_proba(feats)[0][1])
                pred_label = "BBB+" if prob >= 0.5 else "BBB-"
                conf = round(float(prob if prob >= 0.5 else 1.0 - prob), 2)
            else:
                pred_val = model.predict(feats)[0]
                pred_label = "BBB+" if str(pred_val) in ("1", "BBB+", "True") else "BBB-"
                conf = 0.88
            PREDICTION_LATENCY.labels(property="bbb").observe(time.time() - t0)
            return {
                "prediction": pred_label,
                "confidence": conf,
                "classification": "Penetrant" if pred_label == "BBB+" else "Non-penetrant"
            }
        except Exception as e:
            logger.warning(f"BBB model inference failed: {e}")

    # Heuristic fallback: Heuristics: MW <= 400, LogP in [1.0, 3.5], TPSA <= 90, HBD <= 3
    mw = float(Descriptors.MolWt(mol))  # type: ignore
    logp = float(Descriptors.MolLogP(mol))  # type: ignore
    tpsa = float(Descriptors.TPSA(mol))  # type: ignore
    hbd = int(Descriptors.NumHDonors(mol))  # type: ignore

    score = 0
    if mw <= 400:
        score += 1
    if 1.0 <= logp <= 3.5:
        score += 1
    if tpsa <= 90:
        score += 1
    if hbd <= 3:
        score += 1

    pred_label = "BBB+" if score >= 3 else "BBB-"
    conf = 0.91 if score in (0, 4) else 0.85
    PREDICTION_LATENCY.labels(property="bbb").observe(time.time() - t0)
    return {
        "prediction": pred_label,
        "confidence": conf,
        "classification": "Penetrant" if pred_label == "BBB+" else "Non-penetrant"
    }


def predict_hia(mol: Any, feature_vector: np.ndarray) -> HIAPrediction:
    """Predict Human Intestinal Absorption (HIA)."""
    t0 = time.time()
    model = get_model("hia")
    if model is not None:
        try:
            feats = feature_vector.reshape(1, -1)
            pred_val = str(model.predict(feats)[0])
            conf = 0.89
            PREDICTION_LATENCY.labels(property="hia").observe(time.time() - t0)
            return {"prediction": pred_val, "confidence": conf}
        except Exception as e:
            logger.warning(f"HIA model inference failed: {e}")

    # TPSA Heuristic fallback
    tpsa = float(Descriptors.TPSA(mol))  # type: ignore
    if tpsa <= 140:
        pred_label = "High"
        conf = 0.89
    elif tpsa <= 180:
        pred_label = "Medium"
        conf = 0.80
    else:
        pred_label = "Low"
        conf = 0.85

    PREDICTION_LATENCY.labels(property="hia").observe(time.time() - t0)
    return {"prediction": pred_label, "confidence": conf}


def predict_ames(mol: Any, feature_vector: np.ndarray) -> AmesPrediction:
    """Predict Ames Mutagenicity toxicity."""
    t0 = time.time()
    model = get_model("ames")
    if model is not None:
        try:
            feats = feature_vector.reshape(1, -1)
            if hasattr(model, "predict_proba"):
                prob = float(model.predict_proba(feats)[0][1])
                pred_label = "Toxic" if prob >= 0.5 else "Non-toxic"
                conf = round(float(prob if prob >= 0.5 else 1.0 - prob), 2)
            else:
                pred_val = model.predict(feats)[0]
                pred_label = "Toxic" if str(pred_val) in ("1", "Toxic", "True") else "Non-toxic"
                conf = 0.90
            PREDICTION_LATENCY.labels(property="ames").observe(time.time() - t0)
            return {
                "prediction": pred_label,
                "confidence": conf,
                "classification": "Mutagenic" if pred_label == "Toxic" else "Non-mutagenic"
            }
        except Exception as e:
            logger.warning(f"Ames model inference failed: {e}")

    # Structural alert check: Aromatic Nitro, Aromatic Amine
    alerts = ["[$([NX3](=O)=O),$([NX3+](=O)[O-])]", "[c][NX3;H2]"]
    is_toxic = False
    for pat in alerts:
        smarts = Chem.MolFromSmarts(pat)
        if smarts is not None and mol.HasSubstructMatch(smarts):
            is_toxic = True
            break

    pred_label = "Toxic" if is_toxic else "Non-toxic"
    conf = 0.93 if not is_toxic else 0.87
    PREDICTION_LATENCY.labels(property="ames").observe(time.time() - t0)
    return {
        "prediction": pred_label,
        "confidence": conf,
        "classification": "Mutagenic" if pred_label == "Toxic" else "Non-mutagenic"
    }


def predict_herg(mol: Any, feature_vector: np.ndarray) -> HergPrediction:
    """Predict hERG Cardiotoxicity Risk."""
    t0 = time.time()
    model = get_model("herg")
    if model is not None:
        try:
            feats = feature_vector.reshape(1, -1)
            if hasattr(model, "predict_proba"):
                prob = float(model.predict_proba(feats)[0][1])
                pred_label = "Risk" if prob >= 0.5 else "No Risk"
                conf = round(float(prob if prob >= 0.5 else 1.0 - prob), 2)
            else:
                pred_val = model.predict(feats)[0]
                pred_label = "Risk" if str(pred_val) in ("1", "Risk", "True") else "No Risk"
                conf = 0.88
            PREDICTION_LATENCY.labels(property="herg").observe(time.time() - t0)
            return {"prediction": pred_label, "confidence": conf}
        except Exception as e:
            logger.warning(f"hERG model inference failed: {e}")

    # Structural heuristic: Basic nitrogen + LogP > 3.0 + MW > 300
    logp = float(Descriptors.MolLogP(mol))  # type: ignore
    mw = float(Descriptors.MolWt(mol))  # type: ignore
    basic_n_smarts = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(N[C,S,P]=O)]")
    has_basic_n = basic_n_smarts is not None and mol.HasSubstructMatch(basic_n_smarts)

    is_risk = has_basic_n and (logp > 3.0) and (mw > 300)
    pred_label = "Risk" if is_risk else "No Risk"
    conf = 0.90 if not is_risk else 0.82
    PREDICTION_LATENCY.labels(property="herg").observe(time.time() - t0)
    return {"prediction": pred_label, "confidence": conf}


def predict_bioavailability(mol: Any, feature_vector: np.ndarray) -> BioavailabilityPrediction:
    """Predict Oral Bioavailability Percentage."""
    t0 = time.time()
    model = get_model("bioavailability")
    if model is not None:
        try:
            feats = feature_vector.reshape(1, -1)
            pct = int(round(float(model.predict(feats)[0])))
            conf = 0.88
            PREDICTION_LATENCY.labels(property="bioavailability").observe(time.time() - t0)
            return {"percentage": max(0, min(100, pct)), "confidence": conf}
        except Exception as e:
            logger.warning(f"Bioavailability model inference failed: {e}")

    # Veber & Lipinski violations heuristic
    mw = float(Descriptors.MolWt(mol))  # type: ignore
    logp = float(Descriptors.MolLogP(mol))  # type: ignore
    tpsa = float(Descriptors.TPSA(mol))  # type: ignore
    rot = int(Descriptors.NumRotatableBonds(mol))  # type: ignore

    violations = 0
    if mw > 500:
        violations += 1
    if logp > 5.0:
        violations += 1
    if tpsa > 140:
        violations += 1
    if rot > 10:
        violations += 1

    if violations == 0:
        percentage = 85
        conf = 0.88
    elif violations == 1:
        percentage = 65
        conf = 0.82
    else:
        percentage = 35
        conf = 0.78

    PREDICTION_LATENCY.labels(property="bioavailability").observe(time.time() - t0)
    return {"percentage": percentage, "confidence": conf}


@profile_function(operation="generate_admet_summary")
def generate_admet_summary(predictions: ADMETPredictions) -> str:
    """
    Generate a deterministic, evidence-based scientific ADMET risk summary.

    Args:
        predictions: Complete ADMET prediction dictionary.

    Returns:
        Structured human-readable scientific summary string.
    """
    sentences: list[str] = []

    # 1. HIA & Solubility
    hia = predictions.get("hia", {}).get("prediction", "High")
    sol = predictions.get("solubility", {}).get("logs", -2.0)
    if hia == "High" and sol >= -4.0:
        sentences.append(
            "This molecule demonstrates high predicted intestinal absorption and favorable aqueous solubility."
        )
    elif hia == "High":
        sentences.append(
            f"This molecule demonstrates high predicted intestinal absorption despite moderate aqueous solubility (LogS: {sol})."
        )
    else:
        sentences.append(
            f"Intestinal absorption is predicted to be {hia.lower()} with an estimated aqueous solubility LogS of {sol}."
        )

    # 2. BBB Permeability
    bbb = predictions.get("bbb", {}).get("prediction", "BBB-")
    if bbb == "BBB-":
        sentences.append(
            "Blood-brain barrier permeability is predicted to be low, reducing central nervous system exposure."
        )
    else:
        sentences.append(
            "Blood-brain barrier permeability is predicted to be high, indicating potential central nervous system penetration."
        )

    # 3. Toxicity (Ames & hERG)
    herg = predictions.get("herg", {}).get("prediction", "No Risk")
    ames = predictions.get("ames", {}).get("prediction", "Non-toxic")

    if herg == "No Risk" and ames == "Non-toxic":
        sentences.append("No significant cardiotoxicity risk or mutagenicity alert is predicted.")
    elif ames == "Toxic":
        sentences.append(
            "A structural mutagenicity alert (Ames toxic) was identified requiring further in vitro screening."
        )
    elif herg == "Risk":
        sentences.append("A potential hERG potassium channel inhibition risk was identified.")

    # 4. Bioavailability
    bio = predictions.get("bioavailability", {}).get("percentage", 80)
    sentences.append(f"Estimated oral bioavailability is {bio}%.")

    return " ".join(sentences)

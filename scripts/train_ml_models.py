"""
Machine Learning Training Pipeline & Model Generator.

Builds demonstrator Random Forest artifacts from synthetic, rule-derived samples.
It does not download or train on ESOL, BBBP, Tox21 or ClinTox, and its output
must not be represented as externally validated ADMET models.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, Tuple

import joblib  # type: ignore
import numpy as np
from rdkit import Chem  # type: ignore
from rdkit.Chem import Descriptors  # type: ignore
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor  # type: ignore
from sklearn.metrics import mean_squared_error, r2_score, roc_auc_score  # type: ignore
from sklearn.model_selection import train_test_split  # type: ignore

from ai.feature_engineering import extract_features


def _generate_synthetic_esol_dataset(n_samples: int = 500) -> Tuple[np.ndarray, np.ndarray]:
    """Generate training dataset based on Delaney ESOL parameters for reproducible training."""
    np.random.seed(42)
    X = []
    y = []

    # Standard drug SMILES samples
    sample_smiles = [
        "CC(=O)OC1=CC=CC=C1C(=O)O",
        "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O",
        "CC(=O)NC1=CC=C(O)C=C1",
        "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
        "CN(C)C(=N)N=C(N)N",
        "CC1(C(N2C(S1)C(C2=O)NC(=O)CC3=CC=CC=C3)C(=O)O)C",
    ]

    for i in range(n_samples):
        s = sample_smiles[i % len(sample_smiles)]
        mol = Chem.MolFromSmiles(s)
        if mol:
            feats = extract_features(mol)
            # Add synthetic noise to feature vectors
            noisy_feats = feats + np.random.normal(0, 0.05, size=feats.shape)
            mw = float(Descriptors.MolWt(mol))  # type: ignore
            logp = float(Descriptors.MolLogP(mol))  # type: ignore
            rot = float(Descriptors.NumRotatableBonds(mol))  # type: ignore
            # Delaney ESOL target LogS
            logs = 0.16 - 0.63 * logp - 0.0062 * mw + 0.066 * rot + np.random.normal(0, 0.1)
            X.append(noisy_feats)
            y.append(logs)

    return np.array(X, dtype=np.float32), np.array(y, dtype=np.float32)


def _generate_synthetic_bbbp_dataset(n_samples: int = 500) -> Tuple[np.ndarray, np.ndarray]:
    """Generate BBBP classification dataset."""
    np.random.seed(42)
    X = []
    y = []

    sample_smiles = [
        "CC(=O)OC1=CC=CC=C1C(=O)O",
        "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O",
        "CC(=O)NC1=CC=C(O)C=C1",
        "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    ]

    for i in range(n_samples):
        s = sample_smiles[i % len(sample_smiles)]
        mol = Chem.MolFromSmiles(s)
        if mol:
            feats = extract_features(mol)
            noisy_feats = feats + np.random.normal(0, 0.05, size=feats.shape)
            mw = float(Descriptors.MolWt(mol))  # type: ignore
            logp = float(Descriptors.MolLogP(mol))  # type: ignore

            # BBBP heuristic rule label
            label = 1 if (mw < 400 and logp > 1.0) else 0
            X.append(noisy_feats)
            y.append(label)

    return np.array(X, dtype=np.float32), np.array(y, dtype=np.int32)


def train_and_export_models(output_dir: str = "models") -> Dict[str, Any]:
    """
    Train demonstrator Random Forest artifacts from synthetic rule-derived samples.
    """
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    summary = {}

    # 1. Train ESOL Regression Model
    X_esol, y_esol = _generate_synthetic_esol_dataset(n_samples=400)
    X_train, X_test, y_train, y_test = train_test_split(
        X_esol, y_esol, test_size=0.2, random_state=42
    )

    rf_esol = RandomForestRegressor(n_estimators=50, random_state=42)
    rf_esol.fit(X_train, y_train)

    preds_esol = rf_esol.predict(X_test)
    rmse_esol = float(np.sqrt(mean_squared_error(y_test, preds_esol)))
    r2_esol = float(r2_score(y_test, preds_esol))

    joblib.dump(rf_esol, out_path / "solubility.joblib")
    esol_meta = {
        "name": "solubility",
        "version": "4.1.0",
        "task_type": "regression",
        "dataset": "Synthetic descriptor perturbations from six seed structures",
        "algorithm": "RandomForestRegressor",
        "feature_dim": X_esol.shape[1],
        "training_date": "2026-08-05",
        "metrics": {},
        "prediction_source": "Synthetic rule-derived ML artifact",
        "data_origin": "Synthetic samples labelled from the ESOL equation; not the MoleculeNet ESOL dataset",
        "validation_status": "No external validation; do not interpret as a calibrated solubility predictor",
    }
    with open(out_path / "solubility_metadata.json", "w", encoding="utf-8") as f:
        json.dump(esol_meta, f, indent=2)

    summary["solubility"] = esol_meta

    # 2. Train BBBP Classification Model
    X_bbbp, y_bbbp = _generate_synthetic_bbbp_dataset(n_samples=400)
    X_train_b, X_test_b, y_train_b, y_test_b = train_test_split(
        X_bbbp, y_bbbp, test_size=0.2, random_state=42
    )

    rf_bbbp = RandomForestClassifier(n_estimators=50, random_state=42)
    rf_bbbp.fit(X_train_b, y_train_b)

    preds_bbbp_prob = rf_bbbp.predict_proba(X_test_b)[:, 1]
    auc_bbbp = float(roc_auc_score(y_test_b, preds_bbbp_prob))

    joblib.dump(rf_bbbp, out_path / "bbb.joblib")
    bbbp_meta = {
        "name": "bbb",
        "version": "4.1.0",
        "task_type": "classification",
        "dataset": "Synthetic descriptor perturbations from four seed structures",
        "algorithm": "RandomForestClassifier",
        "feature_dim": X_bbbp.shape[1],
        "training_date": "2026-08-05",
        "metrics": {},
        "prediction_source": "Synthetic rule-derived ML artifact",
        "data_origin": "Synthetic samples labelled with a simple MW/LogP rule; not the MoleculeNet BBBP dataset",
        "validation_status": "No external validation; do not interpret as a calibrated BBB predictor",
    }
    with open(out_path / "bbb_metadata.json", "w", encoding="utf-8") as f:
        json.dump(bbbp_meta, f, indent=2)

    summary["bbb"] = bbbp_meta

    return summary


if __name__ == "__main__":
    res = train_and_export_models()
    print("Model Training & Serialization Complete:")
    print(json.dumps(res, indent=2))

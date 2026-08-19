"""Train one frozen, research-only affinity baseline on the real BindingDB snapshot.

This script intentionally does not promote its artifact to ``models/``. The output
is a scaffold-held-out research result until independent review, calibration and a
separate external evaluation are complete.
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Tuple

import joblib
import numpy as np
from rdkit import Chem, RDLogger
from scipy.stats import spearmanr
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.metrics import mean_absolute_error, mean_squared_error

RDLogger.DisableLog("rdApp.warning")

BASE_DIR = Path(__file__).resolve().parent.parent
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))

from ai.interaction_features import extract_interaction_features
logging.getLogger("ai.protein").setLevel(logging.ERROR)


def load_features(dataset_path: Path) -> Tuple[Dict[str, np.ndarray], Dict[str, np.ndarray], Dict[str, List[Dict[str, str]]]]:
    """Load frozen rows using the source sequence recorded with each curated target."""
    feature_rows: Dict[str, List[np.ndarray]] = {"train": [], "validation": [], "test": []}
    label_rows: Dict[str, List[float]] = {"train": [], "validation": [], "test": []}
    metadata_rows: Dict[str, List[Dict[str, str]]] = {"train": [], "validation": [], "test": []}
    with dataset_path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            sequence = row.get("target_sequence", "")
            if not sequence:
                continue
            mol = Chem.MolFromSmiles(row["smiles"])
            if mol is None:
                continue
            split = row["split"]
            feature_rows[split].append(extract_interaction_features(mol, sequence))
            label_rows[split].append(float(row["paffinity"]))
            metadata_rows[split].append(row)
    features = {split: np.stack(rows) for split, rows in feature_rows.items()}
    labels = {split: np.asarray(rows, dtype=float) for split, rows in label_rows.items()}
    if any(values.size == 0 for values in features.values()):
        raise ValueError("supported target subset does not populate every frozen split")
    return features, labels, metadata_rows


def evaluate(y_true: np.ndarray, y_pred: np.ndarray) -> Dict[str, float]:
    rho = spearmanr(y_true, y_pred).statistic
    return {
        "mae": round(float(mean_absolute_error(y_true, y_pred)), 4),
        "rmse": round(float(mean_squared_error(y_true, y_pred) ** 0.5), 4),
        "spearman_rho": round(float(rho) if rho is not None else float("nan"), 4),
    }


def train(dataset_path: Path, output_dir: Path, version: str) -> Dict[str, Any]:
    features, labels, metadata = load_features(dataset_path)
    # Fixed before test evaluation: no hyperparameter search or test-set tuning.
    model = ExtraTreesRegressor(
        n_estimators=400, min_samples_leaf=2, max_features=0.5,
        random_state=20260820, n_jobs=-1,
    )
    model.fit(features["train"], labels["train"])
    validation_predictions = model.predict(features["validation"])
    test_predictions = model.predict(features["test"])
    validation_metrics = evaluate(labels["validation"], validation_predictions)
    test_metrics = evaluate(labels["test"], test_predictions)
    # Split-conformal interval calibrated only on validation residuals.
    conformal_q90 = float(np.quantile(np.abs(labels["validation"] - validation_predictions), 0.90, method="higher"))
    test_coverage = float(np.mean(np.abs(labels["test"] - test_predictions) <= conformal_q90))

    output_dir.mkdir(parents=True, exist_ok=True)
    artifact_path = output_dir / f"binding_affinity_{version}.joblib"
    report_path = output_dir / f"binding_affinity_{version}.evaluation.json"
    joblib.dump(model, artifact_path)
    report = {
        "model_status": "research_only_not_deployable",
        "created_at": datetime.now(timezone.utc).isoformat(),
        "dataset": str(dataset_path),
        "dataset_version": version,
        "algorithm": "ExtraTreesRegressor",
        "endpoint": "pKi (exact Ki measurements in nM transformed to -log10(M))",
        "feature_definition": "Molevia interaction features: 1034 ligand descriptors/fingerprint + source target-sequence descriptors/embedding/cross-features",
        "feature_dim": int(features["train"].shape[1]),
        "training_policy": "single fixed configuration; validation and test splits were never used for fitting",
        "record_counts": {split: len(rows) for split, rows in metadata.items()},
        "unique_targets": {split: len({row["target_uniprot"] for row in rows}) for split, rows in metadata.items()},
        "validation": validation_metrics,
        "test": test_metrics,
        "conformal_interval": {"level": 0.90, "validation_absolute_residual_quantile": round(conformal_q90, 4), "test_empirical_coverage": round(test_coverage, 4)},
        "limitations": [
            "The frozen data manifest remains pending independent review.",
            "No calibration, uncertainty model, external dataset evaluation, or prospective validation has been completed.",
            "This artifact is intentionally not loaded by the production application.",
        ],
        "artifact": {"path": str(artifact_path), "sha256": __import__("hashlib").sha256(artifact_path.read_bytes()).hexdigest()},
    }
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description="Train a research-only BindingDB scaffold-held-out affinity baseline.")
    parser.add_argument("--dataset", type=Path, default=Path("data/real/affinity/processed/bindingdb_affinity_2026.08.20-r1.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("models/research"))
    parser.add_argument("--version", default="2026.08.20-r1")
    args = parser.parse_args()
    print(json.dumps(train(args.dataset, args.output_dir, args.version), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

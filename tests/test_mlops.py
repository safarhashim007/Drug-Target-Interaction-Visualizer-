"""
Unit test suite for MLOps infrastructure: DatasetManager, ExperimentTracker, DriftDetector, ExplainabilityEngine.
"""

from typing import Any

import numpy as np
from sklearn.ensemble import RandomForestRegressor

from ml.datasets.dataset_manager import DatasetManager
from ml.evaluation.drift_detector import DriftDetector
from ml.evaluation.explainability import ExplainabilityEngine
from ml.experiments.tracker import ExperimentConfig, ExperimentTracker


def test_dataset_manager_splitting(tmp_path: Any) -> None:
    dm = DatasetManager(base_dir=tmp_path)
    X = np.random.randn(100, 10)
    y = np.random.randn(100)

    meta = dm.create_split("test_ds", "1.0.0", X, y)
    assert meta.num_samples == 100
    assert meta.sha256 is not None

    splits = dm.load_split("test_ds", "1.0.0")
    assert len(splits["X_train"]) == 80
    assert len(splits["X_val"]) == 10
    assert len(splits["X_test"]) == 10


def test_experiment_tracker(tmp_path: Any) -> None:

    tracker = ExperimentTracker(experiment_dir=tmp_path)
    cfg = ExperimentConfig(
        experiment_name="rf_esol_test",
        dataset_name="ESOL",
        dataset_version="1.0.0",
        algorithm="RandomForestRegressor",
        hyperparameters={"n_estimators": 10},
    )

    res = tracker.log_experiment(cfg, {"rmse": 0.15}, execution_time=1.2)
    assert res.experiment_id.startswith("exp_")
    assert res.metrics["rmse"] == 0.15

    exps = tracker.list_experiments()
    assert res.experiment_id in exps


def test_drift_detector() -> None:
    ref = np.random.normal(0, 1, (100, 5))
    curr_same = np.random.normal(0, 1, (100, 5))
    curr_drift = np.random.normal(5, 1, (100, 5))

    res1 = DriftDetector.detect_drift(ref, curr_same, threshold=0.5)
    assert res1["drift_detected"] is False

    res2 = DriftDetector.detect_drift(ref, curr_drift, threshold=0.5)
    assert res2["drift_detected"] is True


def test_explainability_engine() -> None:
    X = np.random.randn(50, 5)
    y = np.random.randn(50)

    rf = RandomForestRegressor(n_estimators=10, random_state=42)
    rf.fit(X, y)

    sample = X[0]
    exp = ExplainabilityEngine.explain_prediction(
        rf, sample, feature_names=["f1", "f2", "f3", "f4", "f5"]
    )
    assert "top_features" in exp
    assert len(exp["top_features"]) == 5

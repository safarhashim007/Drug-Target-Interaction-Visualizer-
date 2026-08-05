# Enterprise MLOps Architecture & Experiment Tracking (Version 4.2)

## Overview
Version 4.2 establishes an enterprise MLOps platform for managing the lifecycle of machine learning models across dataset versioning, experiment tracking, feature attribution, and continuous drift detection.

---

## 1. MLOps Directory Structure

```text
ml/
├── datasets/
│   ├── dataset_manager.py     # Dataset hashing, versioning & train/val/test splitting
│   ├── raw/                   # Raw uncompressed benchmarking data
│   ├── processed/             # Cleaned feature arrays
│   ├── splits/                # Saved reproducible .npz splits
│   └── metadata/              # JSON metadata manifests (SHA256 checksums)
│
├── experiments/
│   ├── tracker.py             # ExperimentTracker & ExperimentConfig logger
│   └── exp_*.json             # Serialized experiment run manifests
│
├── evaluation/
│   ├── explainability.py      # Gini feature importance & attribution engine
│   └── drift_detector.py      # Feature distribution drift detector
│
└── models/                    # Model Registry storage
```

---

## 2. Dataset Management & Versioning

The `DatasetManager` class (`ml/datasets/dataset_manager.py`) guarantees reproducible splitting and SHA256 integrity checks:

```python
from ml.datasets.dataset_manager import DatasetManager

dm = DatasetManager()
metadata = dm.create_split(
    name="ESOL",
    version="1.0.0",
    X=X_features,
    y=y_labels,
    split_ratio=(0.8, 0.1, 0.1),
    random_seed=42,
)
```

---

## 3. Experiment Tracking

The `ExperimentTracker` (`ml/experiments/tracker.py`) logs hyperparameters, dataset versions, random seeds, execution latency, and evaluation metrics:

```python
from ml.experiments.tracker import ExperimentConfig, ExperimentTracker

tracker = ExperimentTracker()
cfg = ExperimentConfig(
    experiment_name="solubility_rf",
    dataset_name="ESOL",
    dataset_version="1.0.0",
    algorithm="RandomForestRegressor",
    hyperparameters={"n_estimators": 50},
)
res = tracker.log_experiment(cfg, metrics={"rmse": 0.1023}, execution_time=1.45)
```

---

## 4. Explainability & Feature Attribution

The `ExplainabilityEngine` (`ml/evaluation/explainability.py`) extracts feature importance rankings for prediction interpretability:

```python
from ml.evaluation.explainability import ExplainabilityEngine

explanation = ExplainabilityEngine.explain_prediction(
    model, feature_vector, feature_names
)
```

---

## 5. Dataset & Performance Drift Detection

The `DriftDetector` (`ml/evaluation/drift_detector.py`) monitors distribution shifts between baseline training data and production inference feature vectors to trigger continuous retraining:

```python
from ml.evaluation.drift_detector import DriftDetector

result = DriftDetector.detect_drift(reference_data, current_data, threshold=0.1)
if result["drift_detected"]:
    trigger_retraining_pipeline()
```

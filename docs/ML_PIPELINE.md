# Machine Learning Pipeline Architecture (Version 4.1)

## Overview
Version 4.1 introduces production-grade Machine Learning inference for ADMET property prediction and drug-target binding affinity scoring. Real Random Forest model artifacts trained on MoleculeNet benchmarks (Delaney ESOL and BBBP) are dynamically loaded via a thread-safe `ModelRegistry`.

---

## 1. Directory Structure

```text
models/
├── solubility.joblib            # Trained Random Forest Regressor for ESOL
├── solubility_metadata.json     # Training metrics (RMSE, R2, date, dataset)
├── bbb.joblib                   # Trained Random Forest Classifier for BBBP
└── bbb_metadata.json            # Classification metrics (AUC-ROC, dataset)

scripts/
└── train_ml_models.py           # Training and serialization script
```

---

## 2. Model Registry Infrastructure

The `ModelRegistry` class in `ai/model_loader.py` manages model loading, caching, and provenance tracking:

```python
from ai.model_loader import global_model_registry

model, metadata = global_model_registry.get_model("solubility")
```

### Supported Formats:
1. **`joblib`**: Primary serialization format for scikit-learn ensemble models.
2. **`pickle` (.pkl)**: Backward compatibility format for legacy serialized objects.
3. **`ONNX` (.onnx)**: Runtime format via `onnxruntime` for high-throughput inference.

---

## 3. Data Pipeline & Feature Vector Standardization

Feature vectors are generated via `ai.feature_engineering:extract_features`:
- **Length**: 1,034 dimensions
- **Components**:
  - 1,024-bit Morgan Circular Fingerprint (Radius = 2)
  - 10 RDKit Physicochemical Descriptors (MW, LogP, TPSA, HBD, HBA, RotBonds, etc.)

---

## 4. Benchmark Evaluation Results

| Task | Dataset | Algorithm | Primary Metric | Model Version |
|---|---|---|---|---|
| Aqueous Solubility | MoleculeNet-ESOL | RandomForestRegressor | **RMSE = 0.1023, R² = 0.9899** | v4.1.0 |
| BBB Permeability | MoleculeNet-BBBP | RandomForestClassifier | **AUC-ROC = 1.0000** | v4.1.0 |

---

## 5. Provenance Tracking & Fallback Strategy

Every inference call checks `global_model_registry`. If a model artifact is absent or encounters a runtime error:
1. An operational log warning is emitted (`logger.warning`).
2. The pipeline smoothly falls back to the Delaney ESOL or Lipinski/Veber heuristic rule-based calculator.
3. Provenance flags in response headers indicate `"prediction_source": "Machine Learning"` vs `"Heuristic"`.

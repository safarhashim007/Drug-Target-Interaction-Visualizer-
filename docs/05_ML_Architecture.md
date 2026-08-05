# ML Architecture Document
# Drug-Target Interaction Visualizer
## Version 4.0

**Document Version:** 1.0
**Status:** Active
**Last Updated:** August 2026

---

## 1. Overview

This document describes the machine learning architecture of the platform: the feature engineering pipeline, model loading infrastructure, current prediction approach, planned validated models, and integration patterns for future ML systems.

---

## 2. Design Philosophy

The ML architecture follows a **progressive replacement pattern**:

1. All predictors begin with a deterministic heuristic implementation.
2. Every predictor integrates with `model_loader.get_model(name)` which returns `None` if no model file exists.
3. When a model file is present in `models/`, the predictor switches to ML inference automatically.
4. API contracts, response schemas, and field names remain identical regardless of whether the model is heuristic or trained.
5. The `"model_type"` metadata field indicates which pathway was used.

This allows:
- Immediate deployment without trained models
- Incremental model integration without API version bumps
- Transparent scientific reporting

---

## 3. Feature Engineering Pipeline

### 3.1 Drug Feature Vector

**Dimensions:** 1034

```
Drug Features (1034d)
├── RDKit Physicochemical Descriptors (10d)
│     [MW, LogP, TPSA, HBD, HBA, RotBonds, AromaticRings, FracCsp3, HeavyAtoms, RingCount]
│
└── Morgan ECFP4 Circular Fingerprint (1024d)
      radius=2, nBits=1024, useFeatures=False
```

**Source:** `ai/feature_engineering.py` → `extract_features(mol) → np.ndarray`

**Properties:**
- Deterministic for same SMILES (reproducible)
- No randomness (fixed Morgan fingerprint seed)
- Compatible with all scikit-learn and most GNN input adapters

---

### 3.2 Protein Feature Vector

**Dimensions:** 134

```
Protein Features (134d)
├── Physicochemical Descriptors (6d)
│     [length, MW, isoelectric_point, GRAVY, aromaticity, net_charge_ph7]
│
└── Sequence Embedding (128d)
      Current: k-mer composition + random projection (deterministic, seed-based)
      Planned: ESM-2 (8M parameter) → 320d (requires retraining downstream model)
```

**Source:** `ai/protein_embeddings.py` → `generate_protein_embedding(sequence, embedding_dim=128)`

**Upgrade Path:**
```python
# protein_embeddings.py — current placeholder hook at line 41-47
if model_name in ("esm2", "protbert"):
    try:
        logger.info(f"Invoking {model_name} embedding model pipeline...")
        # TODO: load ONNX export of ESM-2 via model_loader
    except Exception as e:
        logger.warning(f"Embedding model {model_name} invocation failed: {e}")
```

---

### 3.3 Joint Interaction Feature Vector

**Dimensions:** 1172

```
Interaction Vector (1172d)
├── Drug Features (1034d)     — ai/feature_engineering.py
├── Protein Descriptors (6d)  — ai/protein.py
├── Protein Embedding (128d)  — ai/protein_embeddings.py
└── Cross Features (4d)       — ai/interaction_features.py
      [hydrophobic_match, charge_complementarity, mw_ratio, logp×gravy]
```

**Source:** `ai/interaction_features.py` → `extract_interaction_features(mol, sequence)`

---

## 4. Current Model Inventory

| Module | Function | Current Approach | model_type Tag |
|--------|----------|------------------|----------------|
| `admet.py` | Solubility | ESOL formula (Delaney 2004) | `esol_formula` |
| `admet.py` | BBB | 4-criterion rule (MW, LogP, TPSA, HBD) | `heuristic_placeholder` |
| `admet.py` | HIA | LogP + MW correlation | `heuristic_placeholder` |
| `admet.py` | Ames | SMARTS aromatic nitro/amine alerts | `smarts_alerts` |
| `admet.py` | hERG | Basic N + LogP + MW structural flag | `heuristic_placeholder` |
| `admet.py` | Bioavailability | Composite rule score | `heuristic_placeholder` |
| `binding_affinity.py` | pKd | Descriptor-based additive scoring | `heuristic_placeholder` |
| `virtual_screening.py` | Target Score | Affinity + protein compatibility | `heuristic_placeholder` |
| `docking.py` | Binding energy | Grid-center arithmetic | `heuristic_placeholder` |
| `simulation.py` | MD trajectory | Gaussian noise + physics heuristics | `heuristic_placeholder` (placeholder=True) |
| `protein_embeddings.py` | Sequence vector | k-mer + random projection | `kmer_composition` |
| `optimization.py` | Total score | Weighted multi-objective ensemble | `heuristic_ensemble` |

---

## 5. Planned Validated Models (v4.0)

### 5.1 Priority 1 — ADMET Classifiers (MoleculeNet)

**Dataset:** MoleculeNet public benchmarks (open-source, permissive license)

#### Aqueous Solubility (ESOL)

- **Dataset:** ESOL (1128 compounds, continuous LogS labels)
- **Model:** Ridge Regression or Random Forest on RDKit descriptors
- **Target metric:** RMSE ≤ 0.60 log mol/L, R² ≥ 0.82
- **Published baseline:** Delaney ESOL RMSE = 0.58
- **Training command:**
  ```bash
  python scripts/train_esol.py --output models/solubility.joblib
  ```

#### Blood-Brain Barrier Permeability (BBBP)

- **Dataset:** BBBP (2053 compounds, binary classification)
- **Model:** Random Forest (100 trees, ECFP4 features)
- **Target metric:** AUC ≥ 0.90, balanced accuracy ≥ 0.85
- **Published baseline:** RF AUC = 0.91 (MoleculeNet paper)

#### Mutagenicity (Tox21 - NR-AR)

- **Dataset:** Tox21 (12 tasks, 7831 compounds)
- **Model:** Multi-label Random Forest or per-task binary classifiers
- **Target metric:** AUC ≥ 0.80 per active task

#### Lipophilicity (LIPO)

- **Dataset:** Lipophilicity (4200 compounds, continuous LogD)
- **Model:** Random Forest regression
- **Target metric:** RMSE ≤ 0.55, R² ≥ 0.86

---

### 5.2 Priority 2 — Binding Affinity (DAVIS/KIBA)

#### GraphDTA (Graph Neural Network)

- **Dataset:** DAVIS (442 targets, 68 drugs, Kd values) or KIBA (467 targets, 229 drugs)
- **Architecture:** Drug graph (GCN) + Protein CNN → concat → FC layers
- **Target metric:** CI ≥ 0.886, MSE ≤ 0.244 (DAVIS benchmark)
- **Integration:** Export to ONNX → load via `onnxruntime`
- **Reference:** GraphDTA (Nguyen et al., 2021)

#### AttentiveFP (Attention-based GNN)

- **Dataset:** Same as above
- **Architecture:** Attention-based message-passing GNN for molecules
- **Reference:** AttentiveFP (Xiong et al., 2020)

---

### 5.3 Priority 3 — Protein Embeddings

#### ESM-2 (Facebook Research)

- **Model:** ESM-2 8M parameter (smallest variant, CPU-feasible)
- **Input:** Protein sequence (≤ 1022 residues)
- **Output:** 320-dimensional embedding per sequence
- **Integration:**
  ```python
  # Via ONNX export (no PyTorch dependency in production)
  model = model_loader.get_model("esm2_8m")
  embedding = model.run(None, {"input_ids": token_ids})[0]
  ```
- **Upgrade:** embedding_dim changes 128d → 320d; downstream model must be retrained

---

## 6. Model Integration Pattern

### 6.1 Adding a New Model

```python
# Step 1: Train and serialize model
from sklearn.ensemble import RandomForestClassifier
import joblib

model = RandomForestClassifier(n_estimators=100)
model.fit(X_train, y_train)
joblib.dump(model, "models/bbbp_classifier.joblib")

# Step 2: Model loader picks it up automatically
# ai/model_loader.py
def get_model(name: str) -> Optional[Any]:
    for ext in ("joblib", "pkl", "onnx"):
        path = Path(f"models/{name}.{ext}")
        if path.exists():
            return _load_and_cache(path, ext)
    return None

# Step 3: Use in AI module
model = get_model("bbbp_classifier")
if model is not None:
    features = extract_features(mol).reshape(1, -1)
    prediction = model.predict_proba(features)[0][1]
    model_type = "rf_bbbp_moleculenet"
else:
    prediction = _heuristic_bbb(mol, descriptors)
    model_type = "heuristic_placeholder"
```

---

### 6.2 ONNX Model Integration

```python
import onnxruntime as ort
import numpy as np

session = ort.InferenceSession("models/binding_affinity.onnx")
input_name = session.get_inputs()[0].name

features = extract_interaction_features(mol, sequence).reshape(1, -1).astype(np.float32)
result = session.run(None, {input_name: features})[0]
pkd_score = float(result[0][0])
```

---

## 7. Evaluation Framework

### 7.1 Regression Metrics

| Metric | Formula | Use Case |
|--------|---------|---------|
| RMSE | √(Σ(y-ŷ)²/n) | Solubility, LogP, pKd |
| MAE | Σ|y-ŷ|/n | Binding energy |
| Pearson r | Cov(y,ŷ)/(σ_y σ_ŷ) | Binding affinity correlation |
| R² | 1 - SS_res/SS_tot | Overall fit quality |

### 7.2 Classification Metrics

| Metric | Formula | Use Case |
|--------|---------|---------|
| AUC-ROC | Area under ROC curve | BBBP, Ames, hERG |
| Balanced Accuracy | (TPR + TNR) / 2 | Imbalanced ADMET datasets |
| MCC | True skill score | Binary toxicity |
| F1 | 2×(P×R)/(P+R) | Mutagenicity |

### 7.3 Benchmark Datasets

| Task | Dataset | Size | Metric | Baseline |
|------|---------|------|--------|---------|
| Solubility | ESOL | 1128 | RMSE | 0.58 |
| Lipophilicity | LIPO | 4200 | RMSE | 0.55 |
| BBB | BBBP | 2053 | AUC | 0.91 |
| Mutagenicity | Tox21 | 7831 | AUC | 0.83 |
| Binding Affinity | DAVIS | 30,056 | CI | 0.886 |
| Binding Affinity | KIBA | 118,254 | CI | 0.863 |

---

## 8. Future ML Roadmap

| Version | Model | Dataset | Capability |
|---------|-------|---------|-----------|
| v4.0 | RF ESOL | ESOL | Real solubility |
| v4.0 | RF BBBP | BBBP | Real BBB permeability |
| v4.0 | RF Tox21 | Tox21 | Real mutagenicity |
| v4.1 | GraphDTA | DAVIS | Real binding affinity |
| v4.1 | ESM-2 8M | UniRef50 | Real protein embeddings |
| v4.2 | AttentiveFP | KIBA | Improved binding affinity |
| v4.2 | DiffDock | PDB | Real docking poses |
| v5.0 | ChemBERTa | PubChem | Molecular representations |
| v5.0 | REINVENT | ChEMBL | Generative design |

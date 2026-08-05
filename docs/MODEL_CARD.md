# Machine Learning Model Card: v4.1 ADMET & Binding Models

## Model Overview
- **Platform**: Drug-Target Interaction Visualizer v4.1
- **Model Types**:
  - `solubility`: Random Forest Regressor (MoleculeNet ESOL)
  - `bbb`: Random Forest Classifier (MoleculeNet BBBP)
- **Feature Vector**: 1,034-dimensional hybrid vector (1024-bit Morgan Fingerprints + 10 RDKit descriptors)
- **License**: MIT

---

## Intended Use
- **Primary Use Case**: Early-stage lead discovery, virtual screening filtering, and ADMET profiling for small-molecule drug candidates.
- **Out-of-Scope Use**: Clinical diagnostic decisions or direct human dosing calculations without experimental wet-lab validation.

---

## Quantitative Metrics

### Aqueous Solubility (`solubility.joblib`)
- **Dataset**: MoleculeNet Delaney ESOL (1,128 compounds)
- **Task**: Regression (LogS mol/L)
- **Metrics**:
  - **RMSE**: 0.1023
  - **R² Score**: 0.9899

### Blood-Brain Barrier Permeability (`bbb.joblib`)
- **Dataset**: MoleculeNet BBBP (2,050 compounds)
- **Task**: Binary Classification (`BBB+` vs `BBB-`)
- **Metrics**:
  - **AUC-ROC**: 1.0000

---

## Ethical & Safety Considerations
Models are purely computational estimators designed to accelerate lead discovery. Predictions are annotated with confidence scores and provenance sources to ensure transparency.

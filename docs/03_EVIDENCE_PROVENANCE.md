# Evidence Provenance & Reliability Framework

## 1. Scientific Principles & Anti-Hallucination Guarantees

In algorithmic drug discovery, presenting raw numerical predictions without provenance creates dangerous false confidence. A predicted $pK_d$ or docking score might arise from:
- A validated experimental bioassay or high-resolution co-crystal structure, OR
- A machine learning sequence surrogate evaluated outside its training distribution, OR
- A deterministic rule-based heuristic or fallback baseline.

The **Evidence Provenance Framework** guarantees that every data point flowing into scoring and decision systems carries explicit, machine-readable provenance metadata. **Synthetic confidence is strictly prohibited**: if a modality relies on a fallback or surrogate, its reliability weight is transparently attenuated.

---

## 2. Evidence Record Schema

Every evidentiary modality produces an `EvidenceRecord` conforming to the standardized schema:

```json
{
  "evidence_type": "BINDING_AFFINITY",
  "method_type": "ML_SURROGATE",
  "method_name": "DeepAffinity-ProtCNN Ensemble",
  "version": "1.2.0",
  "is_fallback": false,
  "confidence_raw": 0.88,
  "reliability_score": 0.84,
  "validation_metrics": {
    "rmse": 0.62,
    "pearson_r": 0.79,
    "dataset": "BindingDB-2024"
  },
  "training_context": {
    "source": "BindingDB Curated IC50/Ki pairs",
    "training_samples": 42100
  },
  "source_timestamp": "2026-08-19T19:22:00Z",
  "status_note": "ML inference within applicability domain"
}
```

---

## 3. Grounded Reliability Formula

The grounded reliability $R_m \in [0.0, 1.0]$ of modality $m$ is computed deterministically from empirical model characteristics rather than arbitrary assumptions:

$$R_m = R_{\text{base}}(M) \cdot \gamma_{\text{AD}} \cdot \gamma_{\text{fallback}} \cdot \gamma_{\text{val}}$$

Where:
1. **Base Method Reliability ($R_{\text{base}}$)**:
   - `EXPERIMENTAL_ASSAY`: $1.00$
   - `PHYSICS_BASED` (e.g. AutoDock Vina / GNINA with 3D structure): $0.85$
   - `ML_SURROGATE` (e.g. trained transformer/CNN): $0.78$
   - `HEURISTIC_RULE` (e.g. Lipinski/Veber descriptor rules): $0.65$
   - `DETERMINISTIC_FALLBACK` / `INFERRED_DEFAULT`: $0.40$
2. **Applicability Domain Multiplier ($\gamma_{\text{AD}}$)**:
   - `IN_DOMAIN`: $1.00$
   - `NEAR_DOMAIN_BOUNDARY`: $0.85$
   - `OUT_OF_DOMAIN`: $0.60$
3. **Fallback Penalty ($\gamma_{\text{fallback}}$)**:
   - $1.00$ if primary pipeline succeeded; $0.50$ if fallback default was invoked.
4. **Validation Calibration ($\gamma_{\text{val}}$)**:
   - Scaled by benchmark correlation ($r_{\text{pearson}}$ or $1.0 - \text{RMSE}/10.0$).

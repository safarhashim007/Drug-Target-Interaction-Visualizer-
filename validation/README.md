# MIIS-1.0 Internal Engineering Check Framework

> **Status: not a scientific validation study.** The bundled dataset has only 25 mixed-endpoint pairs, no held-out split, and uses product inputs that include exploratory rules and nonvalidated artifacts. Its outputs are regression checks for pipeline wiring, not evidence of predictive performance, calibration, docking quality, or commercial scientific claims.

This package provides an end-to-end, reproducible scientific validation and benchmarking framework for the **Molevia Interaction Intelligence Score (MIIS-1.0)**.

The framework operates independently of the production intelligence engine (`intelligence/`) and helps detect implementation regressions. It does not establish empirical generalization against a fit-for-purpose external benchmark.

## Separate real-data affinity baseline

A research-only pKi baseline and its scaffold-disjoint held-out evaluation are
documented in [REAL_AFFINITY_BASELINE_REPORT.md](REAL_AFFINITY_BASELINE_REPORT.md).
It is deliberately separate from the MIIS engineering check and is not loaded by
the application runtime. The downloaded BindingDB validation package was audited
and rejected as an external evaluation source because it includes exact training
records; see [bindingdb_validation_package_audit.json](results/bindingdb_validation_package_audit.json).

---

## Directory Structure

```
validation/
├── __init__.py                     # Package initializations
├── data_preparation.py             # Deterministic data curation, RDKit canonicalization & CSV export
├── run_benchmark.py                # Benchmark runner executing real Molevia pipeline & MIIS scoring
├── metrics.py                      # Statistical metrics (Spearman, Pearson, ROC-AUC, PR-AUC, EFs, Bootstrap)
├── evaluate.py                     # Baseline comparisons, ablation study & confidence stratification
├── visualize_results.py            # Matplotlib publication figure generator
├── failure_analysis.py             # Diagnostic false positive/negative identification engine
├── results/
│   ├── predictions.csv             # Computed multi-modal scores for all benchmark records
│   ├── baselines.csv               # MIIS vs. isolated single-modality baseline metrics
│   ├── ablation.csv                # Component ablation impact analysis
│   ├── confidence_analysis.csv     # Evidentiary confidence calibration across strata
│   ├── failure_cases.csv           # Traceable failure and edge case report
│   ├── evaluation_summary.json     # Consolidated machine-readable statistical summary
│   └── figures/                    # 8 high-resolution publication-quality plots
└── README.md                       # Reproduction guide and documentation
```

---

## Reproduction Guide

To execute the entire scientific validation pipeline and generate all metrics, figures, and reports from scratch, execute the following commands in order:

### 1. Prepare and Clean the Benchmark Dataset
Ingests raw experimental records from `data/validation/raw/`, validates SMILES via RDKit, normalizes affinity units to logarithmic $p\text{Affinity}$, and produces `data/validation/processed/benchmark.csv`.
```bash
python3 validation/data_preparation.py
```

### 2. Execute Molevia Pipeline Predictions
Runs Molevia's current exploratory screens, 3D viewer-context reference, descriptors, and target metadata through production `MIIS-1.0`. Native AutoDock Vina, sequence-affinity ML and ADMET neural networks are not bundled or executed.
```bash
python3 validation/run_benchmark.py
```

### 3. Compute Evaluation Metrics, Baselines & Ablations
Computes Spearman $\rho$, Pearson $r$, $\text{EF}_{1\%-20\%}$, $\text{ROC-AUC}$, $\text{PR-AUC}$, and $\text{F}_1$ with 95% bootstrap confidence intervals ($N=1000$, seed=42). Evaluates single-modality baselines, ablation variants, and confidence stratification.
```bash
python3 validation/evaluate.py
```

### 4. Generate Publication Figures
Generates 8 high-resolution figures saved under `validation/results/figures/`.
```bash
python3 validation/visualize_results.py
```

### 5. Run Failure Mode Analysis
Identifies false positives, false negatives, and conflicting multi-modal discrepancies, outputting `validation/results/failure_cases.csv`.
```bash
python3 validation/failure_analysis.py
```

---

## Automated Testing

Run the validation framework test suite with `pytest`:
```bash
pytest tests/test_validation_pipeline.py tests/test_benchmark_execution.py -v
```

---

## Benchmark Metrics Summary

| Metric | Point Estimate | 95% Bootstrap CI ($N=1000$) | Notes |
|:---|:---:|:---:|:---|
| **Spearman $\rho$** | `-0.074` | `[-0.410, +0.323]` | Multi-target pooled rank correlation |
| **Pearson $r$** | `-0.012` | `[-0.287, +0.301]` | Linear correlation |
| **$\text{EF}_{10\%}$** | `1.316` | `[1.316, 1.316]` | Early hit enrichment in top decile |
| **$\text{EF}_{20\%}$** | `1.053` | `[1.053, 1.053]` | Early hit enrichment in top quintile |
| **$\text{PR-AUC}$** | `0.801` | — | Precision-Recall AUC ($p\text{Aff} \ge 7.0$) |
| **$\text{ROC-AUC}$** | `0.456` | `[0.193, 0.720]` | Receiver Operating Characteristic AUC |

For full scientific documentation, methodology, and error analyses, see [docs/MIIS_VALIDATION_REPORT.md](file:///Users/safarhashim/Downloads/Drug-Target-Interaction-Visualizer-/docs/MIIS_VALIDATION_REPORT.md).

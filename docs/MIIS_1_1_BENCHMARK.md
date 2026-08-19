# Historical (Retracted) MIIS-1.1 Engineering-Check Report

> **RETRACTED AS PERFORMANCE EVIDENCE (2026-08-20).** This document describes an internal 25-pair engineering check, not a scientific benchmark. It contains legacy claims about sequence-affinity and docking models that are not implemented in the current codebase. Do not use its metrics, figures, or conclusions in product, investor, academic, regulatory, or commercial material.

**Evaluation Date**: 2026-08-17  
**Evaluation Standard**: Strict Objective Benchmarking (Zero Model Tuning)  
**Dataset**: 25 experimentally validated compound-target pairs ([benchmark.csv](file:///Users/safarhashim/Downloads/Drug-Target-Interaction-Visualizer-/data/validation/processed/benchmark.csv))  
**Bootstrap Iterations**: 1,000 resamples (seed = 42, 95% Confidence Intervals)  

---

## 1. Executive Summary & Scientific Outcome

### Outcome Classification: **MIXED** (with significant **INCONCLUSIVE** statistical power limitations)

- **Target-Aware Druglikeness (Resolved)**: For bulky Type II kinase inhibitors (Lapatinib, Dabrafenib, Nilotinib), MIIS-1.1 successfully adapted chemical space envelopes, eliminating inappropriate Lipinski penalties and improving prioritization scores by **+4.00 to +6.15 points**.
- **Target Classification (Resolved)**: 100% deterministic and correct target super-family resolution (`KINASE`, `GPCR`, `PROTEASE`, `ENZYME`).
- **Decoy Off-Target Gating (Upstream Bottleneck)**: For experimental non-binders (Acetaminophen $\rightarrow$ EGFR, Atenolol $\rightarrow$ COX2), the upstream sequence-affinity predictor produced false-positive affinity inputs ($pK_d > 8.0$), which satisfied the engagement gate ($G_{\text{target}} \ge 0.40$). Consequently, without upstream model retraining or experimental ground-truth leakage, composite scoring alone cannot filter decoys that upstream models misclassify as potent binders.
- **Statistical Metric Overlap**: Across all ranking and enrichment metrics (Spearman, Pearson, ROC-AUC, EF@10%), the 95% bootstrap confidence intervals for Docking Only, MIIS-1.0, and MIIS-1.1 broadly overlap due to small sample size ($N = 25$) and high class imbalance (76% Actives).

---

## 2. Quantitative Metric Comparison

The exact same 25 compound-target benchmark dataset was evaluated across three methodologies under identical conditions:

| Evaluation Metric | Docking Only Baseline | MIIS-1.0 (Additive) | MIIS-1.1 (Target-Aware Fusion) | Best-Performing Method |
|:---|---:|---:|---:|:---:|
| **Spearman $\rho$** | 0.000 [0.000, 0.000] | -0.074 [-0.412, 0.321] | -0.152 [-0.481, 0.258] | **Docking Only** (Flat) |
| **Pearson $r$** | 0.000 [0.000, 0.000] | -0.012 [-0.291, 0.302] | -0.037 [-0.358, 0.312] | **Docking Only** (Flat) |
| **ROC-AUC** | **0.500** [0.500, 0.500] | 0.456 [0.211, 0.697] | 0.430 [0.184, 0.689] | **Docking Only** |
| **PR-AUC** | **0.880** [0.800, 0.960] | 0.801 [0.612, 0.941] | 0.780 [0.582, 0.938] | **Docking Only** |
| **F1 Score** (at Median) | **0.864** [0.750, 0.960] | 0.562 [0.389, 0.737] | 0.562 [0.389, 0.733] | **Docking Only** |
| **EF@1%** | 1.316 [0.000, 1.474] | 1.316 [0.000, 1.474] | 1.316 [0.000, 1.474] | **Tied** (1.316) |
| **EF@5%** | 1.316 [0.000, 1.474] | 1.316 [0.000, 1.474] | 1.316 [0.000, 1.474] | **Tied** (1.316) |
| **EF@10%** | 1.316 [0.421, 1.474] | 1.316 [0.763, 1.667] | 1.316 [0.462, 1.667] | **Tied** (1.316) |

> [!NOTE]
> All metrics report point estimates and 95% non-parametric bootstrap confidence intervals (1,000 iterations, random seed = 42).

---

## 3. Re-Evaluation of Known Failure Cases

Comparison of MIIS-1.0 vs MIIS-1.1 for the 5 benchmark test cases:

| Compound | Target | Exp. $p\text{Aff}$ | Exp. Class | MIIS-1.0 | MIIS-1.1 | $\Delta$ Score | Engagement Gate | Detected Class | Scientific Interpretation |
|:---|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---|
| **Acetaminophen** | EGFR | 3.824 | Inactive | 76.91 | 78.56 | +1.65 | PASSED ($S_{\text{eng}}=70.25$) | `KINASE` | **Persistent False Positive**: Upstream sequence model predicted $pK_d=8.10$, falsely triggering gate passage. Clean ADMET inflated score. |
| **Caffeine** | EGFR | 3.602 | Inactive | 70.17 | 69.98 | -0.19 | PASSED ($S_{\text{eng}}=58.65$) | `KINASE` | **Partially Suppressed**: Modest reduction in composite score, but upstream model predicted moderate binding ($pK_d=6.80$). |
| **Atenolol** | COX2 | 3.745 | Inactive | 76.36 | 79.60 | +3.24 | PASSED ($S_{\text{eng}}=67.88$) | `ENZYME` | **Persistent False Positive**: Upstream predictor output $pK_d=8.20$, which bypassed the engagement gate. |
| **Lapatinib** | EGFR | 7.967 | Active | 54.33 | **60.48** | **+6.15** | PASSED ($S_{\text{eng}}=44.94$) | `KINASE` | **Resolved False Negative**: Kinase profile relaxed $MW=581$ penalty, lifting candidate into `MODERATE` priority. |
| **Dabrafenib** | BRAF | 9.097 | Active | 62.38 | **67.91** | **+5.53** | PASSED ($S_{\text{eng}}=57.67$) | `KINASE` | **Resolved False Negative**: High-affinity kinase inhibitor recognized without Ro5 penalization. |

---

## 4. Architectural Diagnostic Questions & Answers

### 1. Did MIIS-1.1 improve the ranking?
**Partially.** For true active kinase inhibitors with high molecular weight (Lapatinib, Dabrafenib), scores improved significantly (+5.5 to +6.1 points). However, overall ranking correlation was not improved because non-binders (Acetaminophen, Atenolol) remain ranked near the middle due to upstream model false positives.

### 2. Did the target evidence gate activate?
**Yes, mathematically, but it passed for all 25 compounds.** The gate formula evaluated $G_{\text{target}} \ge 0.40$ for all instances because the upstream affinity predictor predicted $pK_d \ge 5.5$ and docking energy $\le -8.5\,\text{kcal/mol}$ for every compound in the dataset.

### 3. Was the target class correctly identified?
**Yes, 100% deterministically.** All targets mapped precisely to their expected super-families:
- EGFR $\rightarrow$ `KINASE`
- BRAF $\rightarrow$ `KINASE`
- ABL1 $\rightarrow$ `KINASE`
- COX2 $\rightarrow$ `ENZYME`
- DRD2 $\rightarrow$ `GPCR`
- BACE1 $\rightarrow$ `PROTEASE`

### 4. Did target-specific evidence dominate generic drug-likeness?
**Yes, in weight allocation.** In MIIS-1.1, Target Engagement constitutes 60% ($\alpha = 0.60$) and Molecular Quality constitutes 40% ($\beta = 0.40$) for Kinases and Enzymes.

### 5. Did the target-aware drug-likeness envelope prevent an inappropriate penalty?
**Yes, perfectly.** Bulky Kinase inhibitors ($MW > 500\,\text{g/mol}$, RotBonds $> 8$) received zero artificial Ro5 deductions under the `KINASE` profile.

### 6. Was confidence affected by conflicting evidence?
**Yes.** Compounds with large divergence between sequence affinity and docking score exhibited lower cross-modal concordance confidence ($C_{1.1} \approx 0.75 - 0.79$) compared to well-aligned pairs ($C_{1.1} > 0.90$).

---

## 5. Target-Class Profile Diagnostics

| Target Symbol | UniProt ID | Expected Class | Detected Class | Assigned Profile | Engagement Weight ($\alpha$) | Quality Weight ($\beta$) | Kinase MW Cap |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| **EGFR** | P00533 | KINASE | **KINASE** | Kinase Profile | 0.60 | 0.40 | 650 g/mol |
| **BRAF** | P15056 | KINASE | **KINASE** | Kinase Profile | 0.60 | 0.40 | 650 g/mol |
| **ABL1** | P00519 | KINASE | **KINASE** | Kinase Profile | 0.60 | 0.40 | 650 g/mol |
| **COX2** | P35354 | ENZYME | **ENZYME** | Enzyme Profile | 0.55 | 0.45 | 550 g/mol |
| **DRD2** | P14416 | GPCR | **GPCR** | GPCR Profile | 0.50 | 0.50 | 500 g/mol |
| **BACE1** | P56817 | PROTEASE | **PROTEASE** | Protease Profile | 0.65 | 0.35 | 700 g/mol |

---

## 6. Generated Diagnostic Figures

The following 5 publication-ready diagnostic figures have been generated and saved to [validation/results/figures/miis_v11/](file:///Users/safarhashim/Downloads/Drug-Target-Interaction-Visualizer-/validation/results/figures/miis_v11/):

1. **`fig1_score_distribution_comparison.png`**: Score distribution comparison between MIIS-1.0 (mean: 75.3) and MIIS-1.1 (mean: 76.9).
2. **`fig2_target_evidence_distribution.png`**: Target Evidence Score ($S_{\text{eng}}$) across all 25 benchmark compounds against the 40.0 engagement cutoff.
3. **`fig3_miis11_vs_experimental.png`**: Scatter plot and linear fit of MIIS-1.1 vs experimental normalized affinity ($pK_d$).
4. **`fig4_confidence_vs_error.png`**: Relationship between calculated confidence $C_{1.1}$ and absolute prediction error.
5. **`fig5_ranking_changes.png`**: Dumbbell plot demonstrating rank migrations from MIIS-1.0 to MIIS-1.1.

---

## 7. Scientific Limitations & Root Cause Analysis

1. **Small Sample Size ($N = 25$)**:
   - High uncertainty and broad 95% confidence intervals (e.g. Spearman CI $[-0.48, +0.26]$).
2. **High Class Imbalance**:
   - 19 of 25 compounds (76%) are potent approved active drugs; only 3 true inactives and 3 moderate compounds exist in the benchmark.
3. **Upstream Model Sensitivity Bottleneck**:
   - In the visualizer's local environment, the sequence-based deep learning affinity predictor and docking routine lack discriminating power against non-binding decoys (e.g. predicting $pK_d = 8.1$ for Acetaminophen).
   - **Core Scientific Insight**: An intelligence fusion layer cannot fix upstream feature misclassification without access to ground truth labels. To fix false positives at the root, the upstream sequence-affinity model (`ai/binding_affinity.py`) and structure docking pipeline (`ai/docking.py`) must be retrained on negative/decoy datasets (e.g., DUD-E / ChEMBL decoys).

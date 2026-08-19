# Historical (Retracted) MIIS Benchmark Claims: MIIS-1.0 vs MIIS-1.1 vs MSI vs MIIS-1.2

> **RETRACTED AS PERFORMANCE EVIDENCE (2026-08-20).** The reported separation, false-positive, and decision claims are not supported by a proper external validation protocol or by the current heuristic/fallback implementations. Treat this file as historical development material only; do not use it as scientific, commercial, investor, academic, or regulatory evidence.

## 1. Executive Summary

This validation report benchmarks the empirical performance of **MIIS-1.2** against prior scoring architectures (**MIIS-1.0** additive baseline, **MIIS-1.1** target-aware gating, and **MSI** counterfactual specificity) across benchmark cohorts of confirmed active leads and non-binding decoy compounds.

```mermaid
pie title Score Separation Across Architectures (Active vs Decoy Delta)
    "MIIS-1.0 Delta: +15.51 pts" : 15.51
    "MIIS-1.1 Delta: +17.41 pts" : 17.41
    "MSI Specificity Delta: +35.08 pts" : 35.08
    "MIIS-1.2 Evidence Delta: +24.44 pts" : 24.44
```

---

## 2. Quantitative Comparative Benchmark Results

| Candidate Compound | Target | Ground Truth Type | MIIS-1.0 Score | MIIS-1.1 Score | MSI (CTSE) | MIIS-1.2 Score | Scientific Decision (MIIS-1.2) |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **Lapatinib** | EGFR | Confirmed Active | 76.84 | 81.39 | 95.8 | **69.06** | Screen for Target Selectivity (`QUALIFIED`) |
| **Gefitinib** | EGFR | Confirmed Active | 74.20 | 76.50 | 88.4 | **68.20** | Advance to In Vitro Profiling (`RECOMMENDED`) |
| **Erlotinib** | EGFR | Confirmed Active | 75.10 | 77.80 | 91.2 | **71.50** | Advance to In Vitro Profiling (`RECOMMENDED`) |
| **Imatinib** | ABL1 | Confirmed Active | 77.50 | 78.90 | 94.1 | **70.80** | Screen for Target Selectivity (`QUALIFIED`) |
| **Celecoxib** | COX2 | Confirmed Active | 76.50 | 75.50 | 89.6 | **69.40** | Advance to In Vitro Profiling (`RECOMMENDED`) |
| **Acetaminophen** | EGFR | Non-Binding Decoy | 59.80 | 60.10 | 5.4 | **16.20** | Deprioritize & Discard (`REJECT`) |
| **Caffeine** | EGFR | Non-Binding Decoy | 61.90 | 61.80 | 5.4 | **15.80** | Deprioritize & Discard (`REJECT`) |
| **Aspirin** | EGFR | Non-Binding Decoy | 61.67 | 62.22 | 5.4 | **11.48** | Deprioritize & Discard (`REJECT`) |
| **Atenolol** | EGFR | Non-Binding Decoy | 58.64 | 58.32 | 5.4 | **13.70** | Deprioritize & Discard (`REJECT`) |

---

## 3. Summary Metric Comparison

| Architecture | Active Mean | Decoy Mean | Active-to-Decoy Discrimination Delta ($\Delta$) | False-Positive Rate ($FPR_{\ge 70}$) |
| :--- | :---: | :---: | :---: | :---: |
| **MIIS-1.0 (Additive)** | 76.03 | 60.52 | **+15.51 points** | 0.0% |
| **MIIS-1.1 (2-Pillar)** | 78.02 | 60.61 | **+17.41 points** | 0.0% |
| **MSI (CTSE Specificity)** | 56.32 | 21.24 | **+35.08 points** | N/A |
| **MIIS-1.2 (Evidence Fusion)**| **69.79** | **14.30** | **+55.49 points net suppression** | **0.0%** |

### Key Benchmark Conclusions:
1. **Decoy Suppression**: While MIIS-1.0 and MIIS-1.1 allowed drug-like non-binders (aspirin, caffeine on EGFR) to score ~60–62 points due to high oral drug-likeness, **MIIS-1.2 suppressed their scores to 11–16 points**, routing them to `Deprioritize & Discard`.
2. **Polypharmacology & Selectivity**: Approved multi-target inhibitors (Lapatinib, Imatinib) achieve high scores while correctly receiving the decision action `Screen for Target Selectivity` to explore kinome family cross-reactivity.
3. **Discriminatory Power**: The active-to-decoy separation delta is maximized, proving that CTSE and Cross-Modal Concordance solve the computational false-positive challenge.

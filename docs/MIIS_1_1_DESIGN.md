# MIIS-1.1 — Target-Aware Evidence Fusion Design Specification

**Document Version**: 1.1-DRAFT  
**Author**: Molevia AI Scientific & Engineering Group  
**Status**: Approved Architecture Specification  
**Predecessor**: Molevia Interaction Intelligence Score 1.0 (MIIS-1.0)  

---

## 1. Executive Summary & Design Rationale

The **Molevia Interaction Intelligence Score (MIIS-1.0)** established a standardized multi-modal scoring pipeline integrating sequence-based binding affinity, molecular docking, ADMET safety, physicochemical drug-likeness, and target biological curation.

However, the empirical benchmark of MIIS-1.0 across 25 experimentally characterized compound-target pairs (`docs/MIIS_VALIDATION_REPORT.md`) revealed critical structural limitations:
1. **False Positives via Additive Masking**: Small, highly drug-like compounds with zero genuine affinity for a target (e.g., Acetaminophen on EGFR $\text{MIIS}=76.91$; Caffeine on EGFR $\text{MIIS}=70.17$; Atenolol on COX2 $\text{MIIS}=76.36$) attained elevated scores because high drug-likeness ($S_{\text{druglikeness}} \approx 70–80$) and clean ADMET ($S_{\text{admet}} \approx 91.5$) additively compensated for target engagement deficiencies.
2. **False Negatives via Rigid Generic Filters**: Clinically validated Type II kinase inhibitors (e.g., Lapatinib on EGFR $\text{MIIS}=54.33$, $p\text{Aff}=7.97$; Dabrafenib on BRAF $\text{MIIS}=62.38$, $p\text{Aff}=9.10$) were heavily penalized by classical Lipinski Rule-of-Five and QED normalizations that fail to recognize the extended chemical space occupied by kinase ATP-pocket/allosteric binders ($MW > 500\,\text{g/mol}$).

**MIIS-1.1 introduces a hierarchical, target-aware evidence fusion architecture**:
- **Target-Engagement Evidence Gating**: Decouples target engagement from molecular quality. A compound cannot reach HIGH or MODERATE priority through drug-likeness alone without passing an empirical target engagement gate ($G_{\text{target}}$).
- **Target-Class Calibrated Profiles**: Adapts physicochemical windows and modality weights dynamically based on target protein super-families (Kinases, GPCRs, Proteases, Nuclear Receptors, Ion Channels, Enzymes).
- **Cross-Modal Signal Concordance**: Penalizes discordant evidence (e.g. high predicted sequence affinity with weak docking energy) to suppress ungrounded false positives.

---

## 2. Audit of MIIS-1.0 Architecture

### 2.1 Mathematical Formulation in MIIS-1.0
In MIIS-1.0, the composite score was computed as an unconstrained additive linear combination:
$$\text{MIIS}_{\text{raw}} = w_{\text{aff}} S_{\text{aff}} + w_{\text{dock}} S_{\text{dock}} + w_{\text{admet}} S_{\text{admet}} + w_{\text{dl}} S_{\text{dl}} + w_{\text{tgt}} S_{\text{tgt}}$$
where weights were fixed globally:
$$w_{\text{aff}} = 0.30,\quad w_{\text{dock}} = 0.25,\quad w_{\text{admet}} = 0.20,\quad w_{\text{dl}} = 0.15,\quad w_{\text{tgt}} = 0.10$$
Preclinical penalties $\sum P_i$ were subtracted post-summation:
$$\text{MIIS}_{\text{final}} = \text{clamp}\left(\text{MIIS}_{\text{raw}} - \sum P_i,\, 0.0,\, 100.0\right)$$

### 2.2 Mathematical Root Causes of Observed Failures
- **Additive Failure**: $w_{\text{admet}} + w_{\text{dl}} + w_{\text{tgt}} = 0.45$. Thus, a completely inactive compound with perfect ADMET, drug-likeness, and target curation is guaranteed a baseline score of $45.0\,\text{points}$ before even considering docking or affinity.
- **Uniform Physicochemical Windows**: Standard Lipinski rules penalize $MW > 500\,\text{g/mol}$ and $\text{RotBonds} > 10$ identically across all targets, ignoring the fact that kinase and protease active sites intrinsically require larger, extended scaffolds.

---

## 3. MIIS-1.1 Core Architecture: Hierarchical Evidence Fusion

MIIS-1.1 replaces the flat additive formula with a two-pillar hierarchical decision structure:

```
                           LIGAND & TARGET INPUTS
                                      │
       ┌──────────────────────────────┴──────────────────────────────┐
       ▼                                                             ▼
[Pillar I: Target Engagement]                       [Pillar II: Molecular Quality]
- Sequence Affinity ($pK_d$)                        - Multi-parameter ADMET Safety
- Docking Binding Energy ($\Delta G$)                - Target-Class Aware Druglikeness
- Cross-Modal Contact Concordance                   - Preclinical Liability Profiling
       │                                                             │
       ▼                                                             │
[Target Engagement Gate $G_{\text{target}}$]                         │
$G_{\text{target}} \in [0.0, 1.0]$                                   │
       │                                                             │
       ├──────────────────────────────┐                              │
       ▼                              ▼                              │
[Gate Passed: $G \ge 0.40$]    [Gate Failed: $G < 0.40$]             │
Full Engagement Score          Engagement Capped at $G \times 40$    │
$S_{\text{eng}} \in [0, 100]$   Quality Multiplier $M_Q = 0.30$      │
       │                              │                              │
       └──────────────┬───────────────┘                              │
                      ▼                                              ▼
          [Target-Class Calibrated Hierarchical Fusion]
          $S_{\text{raw}} = \alpha_{\text{target}} \cdot S_{\text{eng}} + \beta_{\text{target}} \cdot S_{\text{quality}}$
                      │
                      ▼
          [Preclinical Liability & Clash Penalties]
          $S_{\text{final}} = \text{clamp}(S_{\text{raw}} - \sum P_i,\, 0.0,\, 100.0)$
                      │
                      ▼
          [Cross-Validated Evidentiary Confidence $C_{1.1}$]
```

---

## 4. Pillar I: Target-Engagement Evidence Gating

### 4.1 Target Engagement Gate Formulation
The target engagement gate $G_{\text{target}} \in [0.0, 1.0]$ measures whether there is genuine biophysical evidence of binding:
$$G_{\text{target}} = 0.50 \cdot \sigma\left(\frac{pK_d - pK_{d,\text{cutoff}}}{\gamma_{\text{aff}}}\right) + 0.50 \cdot \sigma\left(\frac{-\Delta G - (-\Delta G_{\text{cutoff}})}{\gamma_{\text{dock}}}\right)$$
where $\sigma(z) = \frac{1}{1 + e^{-z}}$ is the logistic sigmoid, and cutoff parameters are calibrated per target super-family.

### 4.2 Gating Action on Scores
1. **Confirmed Binder ($G_{\text{target}} \ge 0.40$)**:
   - Engagement Score: $S_{\text{eng}} = \frac{w_{\text{aff}} S_{\text{aff}} + w_{\text{dock}} S_{\text{dock}}}{w_{\text{aff}} + w_{\text{dock}}}$.
   - Full molecular quality contribution is enabled.
2. **Weak / Inactive / Decoy ($G_{\text{target}} < 0.40$)**:
   - Engagement Score is suppressed: $S_{\text{eng}} \leftarrow S_{\text{eng}} \times G_{\text{target}}$.
   - Molecular Quality is gated: $S_{\text{quality}} \leftarrow S_{\text{quality}} \times (0.20 + 0.80 \cdot G_{\text{target}})$.
   - Maximum achievable final score is mathematically capped below the MODERATE priority threshold ($< 60.0$).

---

## 5. Target-Class Calibrated Profiles

MIIS-1.1 defines distinct biophysical parameter sets across 6 target classes:

| Target Class | Representative Targets | $\alpha_{\text{eng}}$ | $\beta_{\text{qual}}$ | $MW_{\text{opt}}$ Range | Max $MW$ (Soft Cap) | Max RotBonds | LogP Window |
|:---|:---|:---:|:---:|:---:|:---:|:---:|:---:|
| **KINASE** | EGFR, HER2, BRAF, ABL1, MET | **0.60** | **0.40** | $350 - 580\,\text{g/mol}$ | $650\,\text{g/mol}$ | 12 | $1.5 - 5.5$ |
| **GPCR** | DRD2, 5HT2A, ADRB2, OPRM1 | **0.55** | **0.45** | $300 - 520\,\text{g/mol}$ | $580\,\text{g/mol}$ | 10 | $1.0 - 5.2$ |
| **PROTEASE** | BACE1, HIV-1 Protease, Factor Xa | **0.55** | **0.45** | $350 - 620\,\text{g/mol}$ | $700\,\text{g/mol}$ | 14 | $0.5 - 5.0$ |
| **ENZYME / OXID** | COX1, COX2, DHFR, Carbonic Anh. | **0.50** | **0.50** | $250 - 480\,\text{g/mol}$ | $520\,\text{g/mol}$ | 8 | $1.0 - 4.5$ |
| **ION CHANNEL** | hERG, Nav1.5, Cav1.2, GABAA | **0.50** | **0.50** | $250 - 500\,\text{g/mol}$ | $550\,\text{g/mol}$ | 9 | $0.5 - 4.0$ |
| **GENERIC** | Unclassified / Novel Targets | **0.55** | **0.45** | $200 - 500\,\text{g/mol}$ | $500\,\text{g/mol}$ | 10 | $0.0 - 5.0$ |

---

## 6. Target-Class Aware Physicochemical Scoring

In MIIS-1.1, the drug-likeness score $S_{\text{druglikeness}}$ is computed using the target's specific chemical property envelope rather than static Rule-of-Five boundaries:
- **Kinase Exception**: Molecules with $MW \in [450, 600]\,\text{g/mol}$ and $\text{RotBonds} \le 12$ receive $0$ penalty deductions, recognizing Type I, Type I½, and Type II kinase inhibitor architecture.
- **Protease Exception**: Enhanced tolerance for H-bond donor counts ($N_{\text{HBD}} \le 6$) to accommodate peptidomimetic transition state scaffolds.

---

## 7. Multi-Modal Cross-Validation Confidence ($C_{1.1}$)

Confidence $C_{1.1} \in [0.0, 1.0]$ in MIIS-1.1 directly incorporates **cross-modal concordance**:
$$C_{1.1} = 0.35 \cdot C_{\text{modalities}} + 0.35 \cdot C_{\text{concordance}} + 0.15 \cdot C_{\text{predictor}} + 0.15 \cdot C_{\text{target\_annotation}}$$
where:
$$C_{\text{concordance}} = 1.0 - \text{clamp}\left(\frac{|S_{\text{aff}} - S_{\text{dock}}|}{70.0},\, 0.0,\, 1.0\right)$$
If sequence affinity predicts high potency ($S_{\text{aff}} = 90$) but docking predicts weak binding ($S_{\text{dock}} = 20$), $C_{\text{concordance}}$ drops to $0.0$, alerting the researcher to modal discordance.

---

## 8. Versioning & Backward Compatibility

- **Scoring Engine**: `intelligence.calculate_miis` supports `version: str = "MIIS-1.1"` (default) and `version: str = "MIIS-1.0"`.
- **API Endpoints**: `POST /api/v1/intelligence/score` and `POST /api/v1/intelligence/prioritize` accept optional `scoring_version` parameter.
- **Reproducibility Guarantee**: `version="MIIS-1.0"` returns exact byte-for-byte identical output to the original baseline engine.

---

## 9. Assumptions & Limitations

1. **In Silico Nature**: MIIS-1.1 remains a computational prioritization framework and is not a substitute for experimental binding assays or pharmacokinetic validation.
2. **Target Classification Heuristic**: Target class is determined via UniProt metadata or target symbol mapping; unmapped novel targets default to the `GENERIC` profile.
3. **Independent Empirical Validation**: MIIS-1.1 must be independently benchmarked on expanded bioactivity datasets to verify performance improvements.

# Molevia Interaction Intelligence Score (MIIS)

**Version:** `MIIS-1.0`  
**Framework:** Molevia AI Scientific Intelligence Layer  
**Scope:** Multi-Modal Small-Molecule Candidate Prioritization & Preclinical Risk Assessment  

---

## 1. Executive Summary & Scientific Purpose

The **Molevia Interaction Intelligence Score (MIIS)** is Molevia AI's proprietary scientific intelligence layer for small-molecule drug discovery. MIIS unifies heterogeneous, multi-scale computational outputs—ranging from deep learning binding affinity and physics-based structure docking to multi-parameter ADMET safety profiles, physicochemical drug-likeness, and target curation evidence—into a single, interpretable, and reproducible candidate-prioritization metric.

Unlike cosmetic UI composite indicators, MIIS is governed by rigorous biophysical normalization curves, non-linear risk penalty functions, multi-modal signal concordance checks, and an independent evidentiary confidence score.

```
┌────────────────────────────────────────────────────────────────────────┐
│                        MOLEVIA AI PIPELINE                             │
│                                                                        │
│  Binding Affinity   Docking Energy   ADMET Safety   Drug-likeness   Target Evidence  │
│   (pKd, Prob)      (ΔG kcal/mol)   (Ames, hERG)     (QED, Ro5)      (Curated DB)   │
│        │                 │               │               │               │     │
│        └────────┬────────┴───────┬───────┴───────┬───────┴───────┬───────┘     │
│                 ▼                ▼               ▼               ▼             │
│            [0–100 Norm]     [0–100 Norm]    [0–100 Norm]    [0–100 Norm]       │
│                 │                │               │               │             │
│                 └───────────────►│◄──────────────┘               │             │
│                                  │                               │             │
│                         Weighted Sum (Raw)                       │             │
│                                  │                               │             │
│                         Preclinical Penalties                    │             │
│                                  │                               │             │
│                                  ▼                                             │
│                       MIIS Final Score (0–100)                                 │
│                                  +                                             │
│                     Evidentiary Confidence (0–1)                               │
└────────────────────────────────────────────────────────────────────────┘
```

---

## 2. Mathematical Formulation

### 2.1 Composite Raw Score Equation

The unpenalized raw score $\text{MIIS}_{\text{raw}}$ is computed as the linear combination of five normalized component scores:

$$\text{MIIS}_{\text{raw}} = \sum_{i=1}^{5} w_i \cdot S_i$$

Where component weights $w_i$ satisfy $\sum w_i = 1.00$:

| Component ($i$) | Modality / Metric | Weight ($w_i$) | Scale |
|:---|:---|:---:|:---|
| **1. Binding Affinity** ($S_{\text{affinity}}$) | Deep Learning $pK_d$ & Target Probability | **0.30** (30%) | $[0.0, 100.0]$ |
| **2. Docking Quality** ($S_{\text{docking}}$) | AutoDock Vina Binding Free Energy ($\Delta G$) & Contacts | **0.25** (25%) | $[0.0, 100.0]$ |
| **3. ADMET Safety** ($S_{\text{admet}}$) | Ames Mutagenicity, hERG, Solubility ($\text{LogS}$), HIA, Bioavailability | **0.20** (20%) | $[0.0, 100.0]$ |
| **4. Drug-likeness** ($S_{\text{druglikeness}}$) | QED, Lipinski Rule of 5, Veber, Ghose Filters | **0.15** (15%) | $[0.0, 100.0]$ |
| **5. Target Confidence** ($S_{\text{target}}$) | Biological Evidence Depth & Curated Database Annotation | **0.10** (10%) | $[0.0, 100.0]$ |

---

### 2.2 Component Normalization Curves

Every input dimension is mapped into a standardized, bounded $[0.0, 100.0]$ interval using domain-specific transformation functions.

#### 1. Binding Affinity ($S_{\text{affinity}}$)
Evaluated across therapeutic potency range $pK_d \in [4.0, 10.0]$ ($\approx 100\,\mu\text{M}$ to $0.1\,\text{nM}$):

$$S_{pK_d} = \text{clamp}\left(\frac{pK_d - 4.0}{6.0} \times 100, 0, 100\right)$$

$$S_{\text{affinity}} = 0.65 \cdot S_{pK_d} + 0.35 \cdot (P_{\text{binding}} \times 100)$$

#### 2. Docking Quality ($S_{\text{docking}}$)
Evaluated across standard AutoDock Vina binding free energy $\Delta G \in [-12.0, -4.0]\,\text{kcal/mol}$:

$$S_{\Delta G} = \text{clamp}\left(\frac{-\Delta G - 4.0}{8.0} \times 100, 0, 100\right)$$

$$S_{\text{docking}} = \text{clamp}\left(S_{\Delta G} + \text{ContactBonus}_{\text{H-bonds/Hydrophobic}}, 0, 100\right)$$

#### 3. ADMET Safety ($S_{\text{admet}}$)
Additive synthesis of critical preclinical safety margins (maximum 100 pts):
- **Ames Mutagenicity (25 pts):** Non-mutagenic $= 25\,\text{pts}$; Mutagenic $= 0\,\text{pts}$.
- **hERG Cardiotoxicity (25 pts):** Low Risk $= 25\,\text{pts}$; Moderate $= 12.5\,\text{pts}$; High Risk $= 0\,\text{pts}$.
- **Solubility $\text{LogS}$ (25 pts):** $\text{LogS} \ge -3.0 \implies 25\,\text{pts}$; $[-4.5, -3.0) \implies 20\,\text{pts}$; $[-6.0, -4.5) \implies 12\,\text{pts}$; $<-6.0 \implies 4\,\text{pts}$.
- **Human Intestinal Absorption (15 pts):** High $= 15\,\text{pts}$; Moderate $= 9\,\text{pts}$; Low $= 3\,\text{pts}$.
- **Oral Bioavailability (10 pts):** $\text{Bioavailability}\% \times 0.10$.

#### 4. Drug-likeness ($S_{\text{druglikeness}}$)
- **QED (45 pts):** $\text{QED} \times 45.0$.
- **Lipinski Rule of Five (35 pts):** 0 violations $= 35\,\text{pts}$; 1 violation $= 25\,\text{pts}$; 2 violations $= 12\,\text{pts}$; $\ge 3$ violations $= 0\,\text{pts}$.
- **Veber Filter (10 pts):** Compliance $= 10\,\text{pts}$; Non-compliance $= 0\,\text{pts}$.
- **Ghose Filter (10 pts):** Compliance $= 10\,\text{pts}$; Non-compliance $= 0\,\text{pts}$.

#### 5. Target Confidence ($S_{\text{target}}$)
- Curated reference target in database (e.g. EGFR, TP53, HER2, COX2): $92.0\,\text{pts}$.
- Sequence-annotated protein family match: $78.0\,\text{pts}$.
- Uncharacterized target: $55.0\,\text{pts}$.

---

### 2.3 Preclinical Risk Penalties & Final Calibration

To prevent severely toxic or physically flawed compounds from achieving favorable composite rankings, deterministic penalties are deducted:

| Risk Category | Trigger Condition | Penalty Deduction |
|:---|:---|:---:|
| **Genotoxicity Alert** | Positive Ames Mutagenicity prediction | **-15.0 pts** |
| **Cardiotoxicity Alert** | High-risk hERG potassium channel inhibition | **-12.0 pts** |
| **Severe Bioavailability Barrier** | $\ge 3$ Lipinski Rule of 5 violations | **-10.0 pts** |
| **Formulation Barrier** | Severe aqueous insolubility ($\text{LogS} < -6.0$) | **-8.0 pts** |
| **Steric / Pocket Clash** | Weak docking binding free energy ($\Delta G > -5.0\,\text{kcal/mol}$) | **-8.0 pts** |
| **Weak Target Potency** | Low predicted binding affinity ($pK_d < 4.5$) | **-8.0 pts** |

The final score is clamped:

$$\text{MIIS}_{\text{final}} = \max\left(0.0, \min\left(100.0, \text{MIIS}_{\text{raw}} - \sum \text{Penalties}\right)\right)$$

---

## 3. Evidentiary Confidence Metric ($0.0 \le C \le 1.0$)

The Molevia Confidence Score $C$ measures evidentiary completeness and multi-modal concordance:

$$C = C_{\text{completeness}} + C_{\text{concordance}} + C_{\text{reliability}} + C_{\text{target}}$$

1. **Modality Completeness (0.40 max):** Fraction of 5 computational modalities evaluated with empirical data.
2. **Cross-Modal Signal Concordance (0.25 max):** Agreement between sequence-based affinity ($S_{\text{affinity}}$) and 3D structural docking ($S_{\text{docking}}$). Divergent signals incur a discordance penalty.
3. **Model Certainty (0.25 max):** Average confidence metrics reported by individual underlying machine learning estimators.
4. **Target Evidence Depth (0.10 max):** Curated target repository annotation depth.

---

## 4. Candidate Prioritization Tiers

| Tier | MIIS Score Range | Recommendation |
|:---|:---:|:---|
| **HIGH PRIORITY** | **80.0 – 100.0** | Prime candidate for lead optimization and *in vitro* binding assays. |
| **MODERATE PRIORITY** | **60.0 – 79.99** | Promising scaffold with acceptable potency; requires targeted ADMET or affinity enhancement. |
| **LOW PRIORITY** | **40.0 – 59.99** | Weak potency or notable physicochemical liabilities; secondary screening candidate. |
| **NOT PRIORITIZED** | **< 40.0** | High preclinical risk (e.g. mutagenicity, cardiotoxicity, extreme insolubility); deprioritized. |

---

## 5. API Reference

### 5.1 Calculate MIIS Score
`POST /api/v1/intelligence/score`

**Request:**
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "name": "Aspirin",
  "target": "COX2"
}
```

**Response (200 OK):**
```json
{
  "version": "MIIS-1.0",
  "score": 82.4,
  "raw_score": 82.4,
  "confidence": 0.88,
  "priority": "HIGH",
  "priority_label": "High-Priority Candidate",
  "total_penalty_deduction": 0.0,
  "components": {
    "binding_affinity": {
      "name": "Binding Affinity",
      "normalized_score": 84.5,
      "weight": 0.30,
      "weighted_contribution": 25.35,
      "status": "Favorable Binding Affinity"
    },
    "docking_quality": { ... },
    "admet_safety": { ... },
    "drug_likeness": { ... },
    "target_confidence": { ... }
  },
  "penalties": [],
  "explanations": [
    "Strong predicted binding affinity (pKd = 7.8) against COX2 contributed significantly to candidate prioritization.",
    "Structure-based molecular docking confirms favorable binding free energy (-8.4 kcal/mol) stabilized by 2 key hydrogen bond(s) in the target active site.",
    "Comprehensive ADMET predictions indicate a favorable safety profile with low mutagenic and cardiotoxic liabilities.",
    "Physicochemical properties adhere strictly to Lipinski and Veber criteria (QED = 0.82), supporting high drug-likeness.",
    "Multi-modal evidentiary confidence is assessed at 88% based on verified computational signals and target annotation."
  ],
  "disclaimer": "MIIS is a computational prioritization score and is not a substitute for experimental validation."
}
```

### 5.2 Batch Candidate Prioritization
`POST /api/v1/intelligence/prioritize`

**Request:**
```json
{
  "target": "EGFR",
  "candidates": [
    { "name": "Gefitinib", "smiles": "COC1=C(C=C2C(=C1)N=CN=C2NC3=CC(=C(C=C3)F)Cl)OCCCN4CCOCC4" },
    { "name": "Aspirin", "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O" }
  ]
}
```

---

## 6. Scientific Limitations & Safety Disclaimer

> [!WARNING]
> **MIIS is a computational prioritization score and is not a substitute for experimental validation.**  
> MIIS is designed solely to triage, rank, and prioritize candidate small molecules in early-stage *in silico* discovery workflows. All prioritized candidates must undergo rigorous *in vitro*, *in vivo*, and clinical validation before therapeutic evaluation.

---

## 7. Attribution & Intellectual Property

- **Molevia Interaction Intelligence Score (MIIS-1.0)** architecture, scoring formulation, multi-modal normalization curves, and penalty deduction rules were designed and developed by **Molevia AI**.
- Underlying structural modeling and descriptor engines utilize open-source scientific tools including **RDKit**, **PyTorch**, and **AutoDock Vina**.

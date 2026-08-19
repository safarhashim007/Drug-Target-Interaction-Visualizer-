# MIIS-1.2 Multi-Modal Evidence Fusion Specification

## 1. Architectural Evolution

The **Molevia Interaction Intelligence Score (MIIS)** has evolved through three versions:

| Version | Core Architecture | Key Capabilities | Limitations |
| :--- | :--- | :--- | :--- |
| **MIIS-1.0** | Fixed 5-Component Additive Linear Model | Direct weighted sum across 5 modalities | Additive fallacy: highly drug-like decoys score high despite zero target engagement. |
| **MIIS-1.1** | 2-Pillar Target-Aware Evidence Fusion & Gating | Hard biophysical engagement gate $G_{\text{target}}$ and target-class envelopes | Lacked proteome-wide counterfactual specificity controls. |
| **MIIS-1.2** | Complete Hierarchical Multi-Modal Evidence Fusion | Integrates CTSE Specificity ($\lambda_{\text{spec}}$), Chemical Space AD ($\gamma_{\text{AD}}$), and Multi-Modal Concordance ($\mu_{\text{concordance}}$) | State-of-the-art computational prioritization framework. |

---

## 2. Complete Mathematical Formulation (MIIS-1.2)

### 2.1 Pillar I: Target Engagement ($S_{\text{eng}}$)
$$S_{\text{eng}} = w_{\text{aff}} \cdot S_{\text{affinity}} + w_{\text{dock}} \cdot S_{\text{docking}}$$

### 2.2 Pillar II: Molecular Quality ($S_{\text{qual}}$)
$$S_{\text{qual}} = w_{\text{admet}} \cdot S_{\text{admet}} + w_{\text{dl}} \cdot S_{\text{druglikeness}} + w_{\text{tc}} \cdot S_{\text{target\_evidence}}$$

### 2.3 Target Engagement Gating Factor ($G_{\text{target}}$)
$$G_{\text{target}} = \begin{cases}
1.00 & \text{if } S_{\text{affinity}} \ge \text{Cutoff}_{\text{aff}} \text{ AND } S_{\text{docking}} \ge \text{Cutoff}_{\text{dock}} \\
\max\left(0.15, \frac{S_{\text{eng}}}{100.0}\right) & \text{otherwise (Engagement Deficit)}
\end{cases}$$

### 2.4 Specificity Multiplier ($\lambda_{\text{spec}}$)
Derived from the Molevia Specificity Index ($\text{MSI} \in [0, 100]$):

$$\lambda_{\text{spec}} = \begin{cases}
1.00 + 0.15 \cdot \left(\frac{\text{MSI} - 80.0}{20.0}\right) \in [1.00, 1.15] & \text{if } \text{MSI} \ge 80.0 \text{ (HIGHLY\_SPECIFIC)} \\
1.00 & \text{if } 60.0 \le \text{MSI} < 80.0 \text{ (TARGET\_PREFERRED / FAMILY\_SELECTIVE)} \\
0.80 + 0.20 \cdot \left(\frac{\text{MSI} - 35.0}{25.0}\right) \in [0.80, 1.00] & \text{if } 35.0 \le \text{MSI} < 60.0 \text{ (AMBIGUOUS)} \\
0.50 + 0.30 \cdot \left(\frac{\text{MSI}}{35.0}\right) \in [0.50, 0.80] & \text{if } \text{MSI} < 35.0 \text{ (NON\_SPECIFIC)}
\end{cases}$$

### 2.5 Master Evidence Fusion Equation

$$\text{RawScore} = \left[ \alpha \cdot S_{\text{eng}} \cdot G_{\text{target}} \cdot \lambda_{\text{spec}} + \beta \cdot S_{\text{qual}} \right] \cdot \mu_{\text{concordance}}$$

$$\text{FinalScore} = \max\left(0.0, \min\left(100.0, \text{RawScore} - \sum \text{Deductions}\right)\right)$$

Where $\alpha = 0.55$, $\beta = 0.45$ by default (dynamically tailored per target class).

---

## 3. Version Gating & Backward Compatibility

MIIS-1.2 is strictly gated behind `version="MIIS-1.2"`. All legacy pipelines calling `calculate_miis(version="MIIS-1.0")` or `calculate_miis(version="MIIS-1.1")` execute their respective legacy algorithms with bit-level reproducibility.

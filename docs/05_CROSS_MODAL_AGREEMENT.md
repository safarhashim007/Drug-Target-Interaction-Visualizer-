# Cross-Modal Evidence Agreement & Conflict Detection

## 1. Multi-Modal Concordance Overview

In computational drug discovery, single modalities frequently produce contradictory signals:
- A sequence model predicts high affinity ($pK_d = 8.5$), but 3D molecular docking finds steric clash or poor binding energy ($\Delta G = -4.5\text{ kcal/mol}$).
- A sequence model predicts potent binding, but CTSE background testing reveals non-specific binding across all control targets ($\text{MSI} = 8.0$).

The **Cross-Modal Evidence Agreement Engine** cross-validates sequence affinity, 3D structural docking, target specificity (MSI), and ADMET safety to detect computational artifacts before candidate scoring.

---

## 2. Multi-Modal Conflict Checks

The engine executes 4 automated conflict checks:

```mermaid
graph TD
    Aff[Sequence Affinity] --> Conflict1{Affinity vs Docking Delta > 35 pts?}
    Dock[3D Docking Energy] --> Conflict1
    Conflict1 -- Yes --> C1[Conflict: Sequence/Structure Discrepancy]
    
    Aff --> Conflict2{High Affinity + Non-Specific MSI?}
    MSI[CTSE Target Specificity] --> Conflict2
    Conflict2 -- Yes --> C2[Conflict: Promiscuous / False-Positive]
    
    Dock --> Conflict3{Strong Docking + Low Affinity?}
    Conflict3 -- Yes --> C3[Conflict: Structural Overfitting]
    
    ADMET[ADMET Safety] --> Conflict4{Potent Binding + Severe Toxicity?}
    Conflict4 -- Yes --> C4[Conflict: Toxic Potent Lead]
    
    C1 --> Attenuator[Concordance Attenuator]
    C2 --> Attenuator
    C3 --> Attenuator
    C4 --> Attenuator
    Attenuator --> MuFactor["Attenuation Factor μ_concordance ∈ [0.65, 1.00]"]
```

### 2.1 Delta Attenuation Formula

Let $\Delta_{\text{aff-dock}} = |S_{\text{affinity}} - S_{\text{docking}}|$ denote the absolute discrepancy between normalized sequence affinity and 3D docking quality ($0 \le \Delta \le 100$).

The concordance attenuation factor $\mu_{\text{concordance}}$ is calculated as:

$$\mu_{\text{concordance}} = \begin{cases}
1.00 & \text{if } \Delta_{\text{aff-dock}} \le 20.0 \text{ and Specificity is Concordant} \\
1.00 - 0.15 \cdot \left(\frac{\Delta_{\text{aff-dock}} - 20.0}{30.0}\right) & \text{if } 20.0 < \Delta_{\text{aff-dock}} \le 50.0 \\
0.70 & \text{if } \Delta_{\text{aff-dock}} > 50.0 \\
0.65 & \text{if High Affinity combined with NON\_SPECIFIC MSI}
\end{cases}$$

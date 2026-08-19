# Mathematical Formulation: Molevia Specificity Index (MSI)

## 1. Mathematical Definition & Core Statistics

Let $y_0$ denote the predicted affinity score ($pK_d$) of the candidate compound for the requested query target $T_0$.
Let $\mathcal{Y}_{\text{rel}} = \{y_{\text{rel}, 1}, y_{\text{rel}, 2}, \dots, y_{\text{rel}, M}\}$ denote the set of predicted affinities across $M$ related target homologues.
Let $\mathcal{Y}_{\text{unrel}} = \{y_{\text{unrel}, 1}, y_{\text{unrel}, 2}, \dots, y_{\text{unrel}, N}\}$ denote the set of predicted affinities across $N$ unrelated background control targets.

### 1.1 Robust Background Distribution Estimation

Because bioactivity distributions across small panels may exhibit outliers or skewness, we compute both parametric and non-parametric statistics:

$$\bar{y}_{\text{unrel}} = \frac{1}{N} \sum_{i=1}^N y_{\text{unrel}, i}, \quad \tilde{y}_{\text{unrel}} = \text{Median}(\mathcal{Y}_{\text{unrel}})$$

$$\sigma_{\text{unrel}} = \sqrt{\frac{1}{N-1} \sum_{i=1}^N (y_{\text{unrel}, i} - \bar{y}_{\text{unrel}})^2 + \epsilon}$$

where $\epsilon = 10^{-6}$ prevents division by zero in homogeneous panels.

### 1.2 Specificity Margins & Standardized $z$-Scores

The **unrelated specificity margin** ($\Delta_{\text{unrel}}$) measures the absolute potency advantage of the compound against unrelated targets:

$$\Delta_{\text{unrel}} = y_0 - \tilde{y}_{\text{unrel}}$$

The **standardized specificity $z$-score** ($z_{\text{unrel}}$) quantifies how many standard deviations the query target interaction exceeds background noise:

$$z_{\text{unrel}} = \frac{y_0 - \bar{y}_{\text{unrel}}}{\sigma_{\text{unrel}}}$$

The **family-selective delta** ($\Delta_{\text{rel}}$) assesses potency differentiation within the target gene family:

$$\Delta_{\text{rel}} = y_0 - \tilde{y}_{\text{rel}}$$

The **empirical percentile rank** ($\text{PR}$) quantifies rank position relative to the background:

$$\text{PR} = \frac{1}{N} \sum_{i=1}^N \mathbf{1}(y_{\text{unrel}, i} \le y_0) \times 100\%$$

---

## 2. Sigmoid Calibration to $[0.0, 100.0]$

To transform the unbounded $z$-score and margin into a bounded, well-behaved specificity index without clipping boundaries, MSI applies a calibrated logistic sigmoid transformation:

$$\text{MSI} = \frac{100.0}{1.0 + \exp\left(-\left(k_z \cdot z_{\text{unrel}} + k_m \cdot \Delta_{\text{unrel}} - b_0\right)\right)}$$

### Calibrated Hyperparameters:
- $k_z = 1.20$: Sensitivity coefficient for background standard deviation separation.
- $k_m = 0.80$: Sensitivity coefficient for absolute $pK_d$ margin (in log units).
- $b_0 = 0.60$: Center-point offset ensuring that neutral compounds ($z=0, \Delta=0$) receive $\text{MSI} \approx 35.4$, while active selective leads achieve $\text{MSI} \ge 85.0$.

---

## 3. Strict Classification Decision Boundaries

MSI categorizes every compound-target interaction into one of six mutually exclusive, deterministic classifications:

| Specificity Classification | Statistical Criteria | Biological Interpretation |
| :--- | :--- | :--- |
| **`HIGHLY_SPECIFIC`** | $z_{\text{unrel}} \ge 1.75$ AND $\Delta_{\text{unrel}} \ge 1.25$ ($>17\times$ selectivity) | Potent on-target interaction with distinct proteome selectivity. |
| **`TARGET_PREFERRED`** | $z_{\text{unrel}} \ge 1.00$ AND $\Delta_{\text{unrel}} \ge 0.60$ ($>4\times$ selectivity) | Favorable target preference over unrelated targets; modest selectivity window. |
| **`FAMILY_SELECTIVE`** | $\Delta_{\text{unrel}} \ge 0.60$ AND $|\Delta_{\text{rel}}| \le 0.50$ | Binds target family homologues with similar affinity (e.g. pan-kinase or dual inhibitor). |
| **`AMBIGUOUS`** | $0.0 \le z_{\text{unrel}} < 1.00$ OR $0.0 \le \Delta_{\text{unrel}} < 0.60$ | Margin above background is insufficient to confirm genuine target selectivity. |
| **`NON_SPECIFIC`** | $z_{\text{unrel}} < 0.0$ OR $\Delta_{\text{unrel}} < 0.0$ | Promiscuous binder or computational false-positive; interaction does not exceed background. |
| **`INSUFFICIENT_EVIDENCE`**| $N < 3$ background control targets evaluated | Insufficient panel size to estimate robust distribution statistics. |

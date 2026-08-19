# Chemical Space Applicability Domain Specification

## 1. Concept & Rationale

Machine learning and cheminformatics surrogates are only valid within the **chemical space** represented in their training data. When a computational pipeline evaluates an extreme structural outlier (e.g. molecular weight > 1200 Da, LogP > 9.0, or containing reactive transition metals), the model will output arbitrary predictions that have no biological meaning.

The **Chemical Space Applicability Domain (AD)** module calculates bounding box conformance and boundary proximity across 9 physicochemical descriptors to determine model validity before scoring.

---

## 2. Chemical Space Bounding Box Thresholds

The bounding box is defined across small-molecule therapeutic space:

| Molecular Property | Optimal Range (`IN_DOMAIN`) | Extended Boundary (`NEAR_BOUNDARY`) | Out of Domain (`OUT_OF_DOMAIN`) |
| :--- | :--- | :--- | :--- |
| **Molecular Weight (MW)** | $150.0 \le \text{MW} \le 750.0\text{ Da}$ | $100.0 \le \text{MW} < 150.0$ OR $750.0 < \text{MW} \le 900.0$ | $\text{MW} < 100.0$ OR $\text{MW} > 900.0\text{ Da}$ |
| **Lipophilicity (cLogP)** | $-2.5 \le \text{LogP} \le 6.0$ | $-4.0 \le \text{LogP} < -2.5$ OR $6.0 < \text{LogP} \le 7.5$ | $\text{LogP} < -4.0$ OR $\text{LogP} > 7.5$ |
| **Polar Surface Area (TPSA)**| $10.0 \le \text{TPSA} \le 180.0\text{ \AA}^2$ | $0.0 \le \text{TPSA} < 10.0$ OR $180.0 < \text{TPSA} \le 220.0$ | $\text{TPSA} > 220.0\text{ \AA}^2$ |
| **Hydrogen Bond Donors (HBD)**| $0 \le \text{HBD} \le 6$ | $7 \le \text{HBD} \le 8$ | $\text{HBD} > 8$ |
| **Hydrogen Bond Acceptors (HBA)**| $1 \le \text{HBA} \le 12$ | $13 \le \text{HBA} \le 15$ | $\text{HBA} > 15$ |
| **Rotatable Bonds (NRot)** | $0 \le \text{NRot} \le 12$ | $13 \le \text{NRot} \le 16$ | $\text{NRot} > 16$ |
| **Fraction $sp^3$ Carbons (Fsp3)** | $0.05 \le \text{Fsp3} \le 0.85$ | $0.00 \le \text{Fsp3} < 0.05$ OR $0.85 < \text{Fsp3} \le 1.00$ | N/A |
| **Heavy Atom Count** | $8 \le N_{\text{heavy}} \le 65$ | $5 \le N_{\text{heavy}} < 8$ OR $65 < N_{\text{heavy}} \le 80$ | $N_{\text{heavy}} < 5$ OR $N_{\text{heavy}} > 80$ |
| **Allowed Elements** | Standard Organic: `H, C, N, O, F, P, S, Cl, Br, I` | N/A | Non-organic elements (`B, Si, Se, As, metals`) |

---

## 3. Boundary Proximity Decay & Confidence Modulation

For compounds residing near the domain boundaries, confidence is modulated through a smooth polynomial decay rather than an abrupt step function:

$$\gamma_{\text{AD}} = \begin{cases} 
1.00 & \text{if all properties in optimal range} \\
1.00 - 0.15 \cdot \left(\frac{N_{\text{boundary\_violations}}}{3}\right) & \text{if NEAR\_DOMAIN\_BOUNDARY} \quad (\gamma_{\text{AD}} \in [0.70, 0.85]) \\
0.55 & \text{if OUT\_OF\_DOMAIN}
\end{cases}$$

# Scientific Limitations & In Silico Boundary Disclaimers

## 1. Computational Assumptions & Surrogates

Molevia AI is an advanced in silico computational candidate prioritization engine. Its scores and decisions are hypotheses derived from mathematical models and surrogate predictions. **No in silico score guarantees in vitro or in vivo biological activity.**

### 1.1 Key Scientific Boundaries:
1. **Binding Affinity Surrogates**: Sequence-based affinity models predict statistical associations from curated databases (e.g. BindingDB, ChEMBL). They do not account for allosteric modulation, conformational induced fit, or kinetic residence time ($k_{\text{off}}$).
2. **Docking Approximation**: Rigid-receptor molecular docking approximates gas-phase binding free energies using empirical scoring functions. Solvation entropy, water-mediated hydrogen bonds, and target conformational flexibility require explicit Molecular Dynamics (MD) or FEP calculations.
3. **Counterfactual Panel Size**: CTSE evaluates a representative panel of 8–14 background targets. While highly effective at identifying promiscuous binders and family selectivity, it does not screen against the entire human proteome (>20,000 proteins).
4. **Preclinical ADMET**: In silico ADMET predictions reflect physicochemical heuristics and statistical QSAR classifiers; they cannot replace experimental microsomal stability assays, CYP inhibition profiling, or animal PK studies.

---

## 2. Experimental Validation Requirements

Every candidate prioritized by Molevia AI (`RECOMMENDED` or `QUALIFIED`) must undergo empirical wet-lab validation before progression:
- **Surface Plasmon Resonance (SPR)** or **Isothermal Titration Calorimetry (ITC)** for binding thermodynamics and $K_d$ determination.
- **Enzymatic IC50 / Cell-Based Functional Assays** across target homologues to confirm selectivity windows.
- **X-Ray Crystallography / Cryo-EM** for 3D co-structure verification.

# Counterfactual Target Specificity Engine (CTSE) Specification

## 1. Scientific Overview & Problem Statement

In computational drug discovery, single-target affinity prediction models frequently suffer from **promiscuity inflation** and **non-specific false positives**. An in silico sequence-based or structural model may predict a favorable binding interaction ($pK_d > 8.0$) for a small, non-specific molecule (e.g. caffeine, acetaminophen, aspirin against EGFR kinase) simply because the molecule possesses standard drug-like physicochemical properties or matches generic lipophilic features in the catalytic cleft.

The **Counterfactual Target Specificity Engine (CTSE)** solves this fundamental limitation by evaluating candidate ligands against a dynamic panel of **counterfactual background targets**. By comparing the candidate's affinity for the requested target against its affinity across biologically related homologues and orthogonal unrelated target classes, CTSE determines whether an interaction represents **true target-selective engagement** or **broad non-specific promiscuity**.

---

## 2. Dynamic Counterfactual Panel Architecture

CTSE dynamically constructs a structured panel of background targets for each evaluation:

```mermaid
graph TD
    Query[Query Target e.g. EGFR - KINASE] --> PanelSelector[CTSE Panel Selector]
    PanelSelector --> Rel[Related Pharmacological Targets 3-5 targets]
    PanelSelector --> Unrel[Unrelated Background Targets 5-8 targets]
    Rel --> RelTargets["HER2 (ERBB2), BRAF, ABL1, JAK2"]
    Unrel --> OrthogonalClasses["GPCR: DRD2, ADRB2<br/>ENZYME: COX1, COX2<br/>PROTEASE: MMP9, DPP4<br/>ION CHANNEL: SCN5A<br/>NUCLEAR RECEPTOR: PPARG"]
    RelTargets --> Evaluator[Parallel Multi-Target Evaluation Engine]
    OrthogonalClasses --> Evaluator
    Evaluator --> Stats[Robust Statistical Specificity Engine]
    Stats --> MSI[Molevia Specificity Index MSI Result]
```

### 2.1 Related Targets (3–5 Homologues)
- Selected from the same target superfamily or gene family (e.g., for EGFR: HER2/ERBB2, BRAF, ABL1, JAK2).
- Purpose: Quantifies family-level selectivity and detects off-target liabilities within the same active-site geometry class.

### 2.2 Unrelated Targets (5–8 Orthogonal Controls)
- Selected across diverse target classes:
  - **GPCRs**: Dopamine Receptor D2 (`DRD2`), Beta-2 Adrenergic (`ADRB2`), 5-HT2A (`HTR2A`)
  - **Enzymes**: Cyclooxygenase-1 (`COX1`), Cyclooxygenase-2 (`COX2`)
  - **Proteases**: Matrix Metalloproteinase-9 (`MMP9`), Dipeptidyl Peptidase-4 (`DPP4`)
  - **Ion Channels**: Sodium Channel Nav1.5 (`SCN5A`), Potassium Channel hERG (`KCNH2`)
  - **Nuclear Receptors**: PPAR-gamma (`PPARG`), Estrogen Receptor Alpha (`ESR1`)
- Purpose: Establishes the empirical baseline affinity of the compound against unrelated proteome pockets.

---

## 3. Strict Methodological Consistency

A critical scientific vulnerability in multi-target screening is **methodological bias**. If the query target is evaluated using one predictor (e.g. experimental assay or structural docking) while counterfactual background targets use a separate model, differences in scores reflect model discrepancies rather than biological specificity.

CTSE strictly enforces:
1. **Identical Predictor Pipeline**: The identical feature extraction, representation, and affinity prediction model evaluates all targets in the panel.
2. **Deterministic Sequence Alignment**: Full-length curated UniProt FASTA sequences are retrieved for every target from the centralized target database.
3. **Reproducible Execution**: Thread-safe execution with zero stochastic perturbation.

---

## 4. Multi-Level Caching Strategy

CTSE evaluations execute multi-target predictions concurrently using `ThreadPoolExecutor(max_workers=12)`. To ensure sub-100ms response times for repeat queries, results are cached in a hybrid two-tier cache:
- **L1**: Thread-safe in-memory LRU cache.
- **L2**: Redis distributed cache (with graceful in-memory fallback if Redis is unavailable).
- **Cache Key**: `f"ctse:{smiles}:{target_symbol}:{fasta_hash}"`

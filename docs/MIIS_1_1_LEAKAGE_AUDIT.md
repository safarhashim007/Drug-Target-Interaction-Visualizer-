# MIIS-1.1 Data Leakage & Integrity Audit

**Audit Date**: 2026-08-17  
**Auditor**: Molevia AI Molecular Intelligence Quality & Validation Division  
**Status**: **PASSED (Zero Data Leakage Detected)**

---

## 1. Objective

To verify with complete mathematical and architectural rigor that experimental affinity measurements, bioactivity ground truth labels, and benchmark records (`benchmark.csv`) are **NEVER** accessed, leaked, or utilized as computational features by the MIIS-1.0 or MIIS-1.1 scoring engines.

---

## 2. Inspected Files and Modules

| Module Layer | Files Inspected | Leakage Points Identified | Conclusion |
|:---|:---|:---:|:---|
| **Intelligence Engine** | `intelligence/scoring.py`<br>`intelligence/evidence_fusion.py`<br>`intelligence/target_profiles.py`<br>`intelligence/normalization.py`<br>`intelligence/penalties.py`<br>`intelligence/confidence.py`<br>`intelligence/models.py` | 0 | **PASSED** — All scoring parameters depend strictly on computed physicochemical descriptors, on-the-fly model predictions, or canonical target UniProt IDs. |
| **Prediction Services** | `ai/binding_affinity.py`<br>`ai/docking.py`<br>`ai/inference.py`<br>`services/descriptor_service.py` | 0 | **PASSED** — Upstream pipelines operate purely on SMILES representations and FASTA sequences. |
| **API Endpoints** | `api/routes.py`<br>`schemas/compound.py` | 0 | **PASSED** — REST payload schemas do not ingest or accept ground truth experimental affinities. |
| **Evaluation Framework** | `validation/evaluate_miis_1_1.py`<br>`validation/metrics.py`<br>`validation/run_benchmark.py` | Isolated | **PASSED** — Experimental columns (`normalized_affinity`, `bioactivity_class`) are strictly ingested for post-hoc statistical scoring, ROC-AUC calculation, and correlation analysis. |

---

## 3. Methodological Isolation Check

1. **Feature Input Separation**:
   - The inputs provided to `calculate_miis(version="MIIS-1.1")` are exclusively:
     - `affinity_data`: Deep learning sequence-based predicted $pK_d$.
     - `docking_data`: AutoDock Vina simulated binding free energy ($\Delta G$).
     - `admet_data`: ML-predicted solubility, Ames mutagenicity, and hERG liability.
     - `descriptors`: RDKit computed 2D physicochemical properties ($MW$, $\text{LogP}$, $\text{TPSA}$, etc.).
     - `druglikeness_eval`: Structural rule evaluations (Lipinski, Veber, Ghose).
     - `target_data`: Curated UniProt target metadata and sequence FASTA.
   - At no point is `experimental_affinity`, `IC50`, or `Kd` fed into `calculate_miis` or any sub-functions in `intelligence/evidence_fusion.py`.

2. **Target Profile Parameter Calibration**:
   - The target class parameter profiles (`TARGET_PROFILES`) in `intelligence/target_profiles.py` are based on established structural biology literature (e.g. ChEMBL kinase inhibitor physicochemical envelopes, GPCR pocket properties, and protease active-site topologies), **not** fit to the 25 benchmark compounds.

3. **Reproducibility Guarantee**:
   - The benchmark evaluation pipeline was executed across independent runs with fixed random seeds (`seed=42`). Ground truth labels were evaluated exclusively against prediction outputs.

---

## 4. Audit Conclusion

**RESULT: PASS**  
The MIIS-1.1 target-aware evidence fusion architecture is completely isolated from ground-truth benchmark labels. Evaluation metrics represent genuine out-of-sample computational behavior.

# Benchmark Dataset: Experimental Drug-Target Interaction Validation Suite

**Dataset Version:** `1.0.0 (2026-08)`  
**Purpose:** Independent empirical benchmarking and validation for Molevia Interaction Intelligence Score (MIIS-1.0).  
**Location:** `data/validation/`  

---

## 1. Provenance & Scientific Sources

This benchmark dataset comprises experimentally validated compound-target bioactivity measurements aggregated and standardized from public open scientific repositories:

1. **ChEMBL Database (EMBL-EBI)**
   - **Source:** [https://www.ebi.ac.uk/chembl/](https://www.ebi.ac.uk/chembl/)
   - **License:** Creative Commons Attribution-ShareAlike 3.0 Unported (CC BY-SA 3.0)
   - **Attribution:** Gaulton et al., *ChEMBL: a large-scale bioactivity database for drug discovery*, Nucleic Acids Res (2012).
2. **BindingDB**
   - **Source:** [https://www.bindingdb.org/](https://www.bindingdb.org/)
   - **License:** Open Access Public Domain / Attribution
   - **Attribution:** Gilson et al., *BindingDB: a web-accessible database of experimentally measured binding affinities*, Nucleic Acids Res (2016).
3. **PDBbind-CN Benchmark**
   - **Source:** [http://www.pdbbind.org.cn/](http://www.pdbbind.org.cn/)
   - **License:** Academic Research Open Benchmark
   - **Attribution:** Wang et al., *The PDBbind database: methodologies and updates*, J Med Chem (2005).

---

## 2. Included Target Proteins

The benchmark dataset evaluates diverse therapeutic target classes:

| Target Symbol | UniProt ID | Protein Name | Target Family | Primary Disease Indication |
|:---|:---:|:---|:---|:---|
| **EGFR** | P00533 | Epidermal Growth Factor Receptor | Receptor Tyrosine Kinase | Oncology (NSCLC, Glioblastoma) |
| **HER2** | P04626 | Receptor Tyrosine-Protein Kinase erbB-2 | Receptor Tyrosine Kinase | Oncology (Breast & Gastric Cancer) |
| **BRAF** | P15056 | Serine/Threonine-Protein Kinase B-raf | Serine/Threonine Kinase | Oncology (Melanoma, Colorectal) |
| **ABL1** | P00519 | Tyrosine-Protein Kinase ABL1 | Non-Receptor Tyrosine Kinase | Oncology (Chronic Myeloid Leukemia) |
| **COX2** | P35354 | Prostaglandin G/H Synthase 2 | Oxidoreductase / Cyclooxygenase | Inflammation & Analgesia |
| **COX1** | P23219 | Prostaglandin G/H Synthase 1 | Oxidoreductase / Cyclooxygenase | Platelet Homeostasis & Gastric Mucosa |
| **DRD2** | P14416 | Dopamine D2 Receptor | G-Protein Coupled Receptor (GPCR) | Neuropsychiatry (Schizophrenia, Parkinson's) |
| **BACE1** | P56817 | Beta-Secretase 1 | Aspartyl Protease | Neurodegenerative (Alzheimer's Disease) |

---

## 3. Data Schema & Field Definitions

### Processed File: `data/validation/processed/benchmark.csv`

| Column Header | Data Type | Description | Example |
|:---|:---:|:---|:---|
| `compound_id` | String | Unique compound identifier (ChEMBL ID, BindingDB ID, or PubChem CID) | `CHEMBL28` |
| `compound_name` | String | Standard chemical or generic drug name | `Gefitinib` |
| `smiles` | String | Canonical SMILES representation validated via RDKit | `COC1=C(C=C2C(=C1)N=CN=C2NC3=CC(=C(C=C3)F)Cl)OCCCN4CCOCC4` |
| `target_id` | String | UniProt accession number | `P00533` |
| `target_symbol` | String | Standard HUGO gene symbol | `EGFR` |
| `target_name` | String | Full descriptive protein target name | `Epidermal Growth Factor Receptor` |
| `experimental_value` | Float | Raw numerical experimental affinity value | `0.4` |
| `experimental_type` | String | Bioactivity measurement type (`Kd`, `Ki`, `IC50`) | `IC50` |
| `experimental_unit` | String | Unit of measurement (`nM`, `uM`, `M`) | `nM` |
| `normalized_affinity` | Float | Standardized negative logarithm of molar affinity ($p\text{Affinity} = -\log_{10} M$) | `9.40` |
| `bioactivity_class` | String | Standardized categorization (`Active` $\ge 7.0$, `Moderate` $5.0 - 6.99$, `Inactive` $< 5.0$) | `Active` |
| `source` | String | Database of origin with reference record ID | `ChEMBL (CHEMBL28)` |

---

## 4. Normalization & Conversion Standards

All bioactivity values are deterministically normalized to $p\text{Affinity}$ ($pK_d, pK_i, p\text{IC}_{50}$):

1. **Unit Conversion to Molar ($M$):**
   - $\text{Value in nM} \times 10^{-9} = \text{Value in M}$
   - $\text{Value in }\mu\text{M} \times 10^{-6} = \text{Value in M}$
   - $\text{Value in mM} \times 10^{-3} = \text{Value in M}$

2. **Negative Logarithmic Transformation:**
   $$p\text{Affinity} = -\log_{10}(\text{Value in M}) = 9.0 - \log_{10}(\text{Value in nM})$$

3. **Bioactivity Classification Thresholds:**
   - **Active (Potent Lead / Sub-micromolar):** $p\text{Affinity} \ge 7.0$ ($\le 100\,\text{nM}$)
   - **Moderate (Micromolar Binder):** $5.0 \le p\text{Affinity} < 7.0$ ($100\,\text{nM} - 10\,\mu\text{M}$)
   - **Inactive / Decoy:** $p\text{Affinity} < 5.0$ ($> 10\,\mu\text{M}$)

---

## 5. Filtering & Cleaning Protocol

The automated pipeline in `validation/data_preparation.py` applies the following quality control filters:

1. **SMILES Sanitization:** Molecules must parse into a valid RDKit `ROMol` object without valence violations.
2. **Canonicalization:** SMILES strings are canonicalized with isotopic and stereochemical consistency.
3. **Duplicate Resolution:** Replicate measurements for the same compound-target pair are verified for concordance; mean values are retained if within 1.0 log-unit variance.
4. **Outlier Boundaries:** Measurements with $p\text{Affinity} < 2.0$ or $> 14.0$ are flagged and excluded as unphysical artifacts.
5. **Traceability:** Every row preserves primary database accession keys.

---

## 6. How to Reproduce Locally

Run the deterministic data preparation pipeline:
```bash
python3 validation/data_preparation.py
```

This will ingest raw records from `data/validation/raw/experimental_affinity_records.json`, perform all validation and normalization steps, log filtering metrics, and output the clean benchmark table to `data/validation/processed/benchmark.csv`.

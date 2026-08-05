# Database Design Document
# Drug-Target Interaction Visualizer
## Version 4.0

**Document Version:** 1.0
**Status:** Active
**Last Updated:** August 2026

---

## 1. Overview

The current platform uses **in-memory data structures** for all domain databases. This document describes the logical data model, current implementation details, and the migration path to persistent storage.

All data is loaded at application startup and held in singleton instances. The `BaseDrugLoader` and `GraphBackend` interfaces are designed to support future migration to persistent databases (PostgreSQL, SQLite, Neo4j) without changing application code.

---

## 2. Domain Data Models

### 2.1 DrugRecord

**Source:** `ai/drug_database.py`

| Field | Type | Description |
|-------|------|-------------|
| `name` | str | Primary drug name |
| `smiles` | str | Canonical SMILES representation |
| `mechanism` | str | Mechanism of action description |
| `approved` | bool | FDA/EMA approval status |
| `atc_class` | str | ATC classification code |
| `targets` | List[str] | Known target symbols |
| `indications` | List[str] | Known disease indications |
| `synonyms` | List[str] | Alternative names |
| `chembl_id` | Optional[str] | ChEMBL compound identifier |
| `drugbank_id` | Optional[str] | DrugBank compound identifier |

**Current Storage:** Python dict indexed by `name.lower()` and `smiles`

**Curated Size:** ~30 approved drugs

**Future:** Load from `data/drugs.jsonl` via `DrugBankLoader` or `ChEMBLLoader`

---

### 2.2 DiseaseRecord

**Source:** `ai/disease_database.py`

| Field | Type | Description |
|-------|------|-------------|
| `name` | str | Disease name |
| `icd10` | str | ICD-10 classification code |
| `category` | str | Disease category (e.g., Oncology, Neurology) |
| `prevalence` | str | Prevalence descriptor |
| `targets` | List[str] | Associated target symbols |
| `pathways` | List[str] | Associated biological pathways |
| `ontology_id` | str | Disease Ontology ID (DOID) |

**Current Storage:** Python list + dict

**Curated Size:** ~20 diseases

**Future:** Load from `data/diseases.jsonl` linked to Human Disease Ontology

---

### 2.3 Target (Protein) Record

**Source:** `ai/target_database.py`

| Field | Type | Description |
|-------|------|-------------|
| `symbol` | str | Gene symbol (e.g., EGFR, BRAF) |
| `name` | str | Full protein name |
| `organism` | str | Source organism |
| `uniprot_id` | str | UniProt accession |
| `family` | str | Protein family |
| `disease` | str | Primary disease relevance |
| `fasta` | str | Full FASTA sequence |

**Current Storage:** `TARGET_DATABASE` dict (717 lines, hardcoded)

**Curated Size:** 50 human drug targets

**Future:** Load from `data/targets.jsonl` or directly from UniProt API

---

### 2.4 PathwayRecord

**Source:** `ai/pathways.py`

| Field | Type | Description |
|-------|------|-------------|
| `name` | str | Pathway name |
| `reactome_id` | str | Reactome pathway identifier |
| `go_terms` | List[str] | Gene Ontology terms |
| `gene_list` | List[str] | Associated gene symbols |
| `category` | str | Pathway category |

**Current Storage:** Python list

**Curated Size:** ~40 pathways

**Future:** Load from `data/pathways.jsonl` or Reactome API

---

## 3. Knowledge Graph Schema

### 3.1 Node Schema

```
Node {
    node_id:    str        # Unique identifier, e.g., "DRUG:Aspirin", "TARGET:EGFR"
    node_type:  str        # "Drug" | "Target" | "Disease" | "Pathway" | "ClinicalTrial" | "Publication"
    name:       str        # Human-readable label
    properties: Dict       # Type-specific metadata
}
```

**Node ID Format:**
| Node Type | ID Format |
|-----------|-----------|
| Drug | `DRUG:{name}` |
| Target | `TARGET:{symbol}` |
| Disease | `DISEASE:{name}` |
| Pathway | `PATHWAY:{name}` |
| ClinicalTrial | `TRIAL:{nct_id}` |
| Publication | `PUB:{pmid}` |

---

### 3.2 Edge Schema

```
Edge {
    source_id:  str
    target_id:  str
    edge_type:  str        # See edge types below
    properties: Dict       # Edge-specific metadata (affinity, mechanism, etc.)
    provenance: EdgeProvenance {
        source:         str        # "ChEMBL" | "DrugBank" | "Virtual Screening Engine"
        evidence_type:  str        # "experimental" | "predicted_binding" | "curated"
        confidence:     float      # 0.0 – 1.0
        pmids:          List[str]  # Supporting publication IDs
    }
}
```

**Edge Types:**
| Edge Type | Source Type | Target Type | Key Properties |
|-----------|-------------|-------------|----------------|
| `Drug→Target` | Drug | Target | affinity, mechanism |
| `Target→Disease` | Target | Disease | evidence_type, score |
| `Drug→Disease` | Drug | Disease | trial_phase, indication_status |
| `Target→Pathway` | Target | Pathway | role |
| `Disease→Pathway` | Disease | Pathway | mechanism |
| `Drug→ClinicalTrial` | Drug | ClinicalTrial | phase, status |
| `Drug→Publication` | Drug | Publication | pmid |

---

### 3.3 Current Graph Size

| Entity | Count |
|--------|-------|
| Drug nodes | ~30 |
| Target nodes | ~50 |
| Disease nodes | ~20 |
| Pathway nodes | ~40 |
| ClinicalTrial nodes | ~140 |
| Publication nodes | ~100 |
| **Total Nodes** | **~380** |
| Drug→Target edges | ~200 |
| Target→Disease edges | ~150 |
| Drug→Disease edges | ~140 |
| Target→Pathway edges | ~180 |
| **Total Edges** | **~670+** |

---

## 4. Cache Data Model

### 4.1 Cache Entry Structure

```
{
  key:   str           # e.g., "admet:CC(=O)OC1=CC=CC=C1C(=O)O"
  value: Dict[str, Any]  # Serialized API result
  ttl:   int           # Time-to-live in seconds (default: 3600)
}
```

### 4.2 Cache Key Namespaces

| Namespace | TTL | Description |
|-----------|-----|-------------|
| `desc:` | 3600s | Descriptor calculations |
| `admet:` | 3600s | ADMET predictions |
| `affinity:` | 3600s | Binding affinity predictions |
| `screen:` | 3600s | Virtual screening results |
| `dock:` | 7200s | Docking results |
| `repurpose:` | 7200s | Drug repurposing results |
| `md_sim:` | 7200s | MD simulation results |
| `sar:` | 3600s | SAR analysis results |
| `lead_opt:` | 3600s | Lead optimization results |
| `bioisostere:` | 3600s | Bioisostere suggestions |
| `scaffold:` | 3600s | Scaffold analysis results |
| `pubchem:` | 86400s | PubChem compound lookups |

---

## 5. Future Database Migration Plan

### Phase 1: File-Based Data Loading (v4.0)

Replace hardcoded Python dicts with JSONL files loaded at startup:

```
data/
├── drugs.jsonl       # DrugRecord objects, one per line
├── diseases.jsonl    # DiseaseRecord objects
├── targets.jsonl     # Target protein records + FASTA
└── pathways.jsonl    # Pathway records
```

**Impact:** Zero API change. `DrugBankLoader.load_drugs()` reads from file.

### Phase 2: SQLite Persistence (v4.1)

Replace file loading with SQLite for query support:

```sql
CREATE TABLE drugs (
    id INTEGER PRIMARY KEY,
    name TEXT UNIQUE,
    smiles TEXT,
    mechanism TEXT,
    approved INTEGER,
    chembl_id TEXT,
    drugbank_id TEXT
);

CREATE TABLE drug_targets (
    drug_id INTEGER REFERENCES drugs(id),
    target_symbol TEXT,
    affinity REAL,
    evidence_type TEXT
);
```

### Phase 3: Neo4j Graph Database (v4.2+)

Implement `Neo4jBackend(GraphBackend)`:

```cypher
CREATE (:Drug {name: "Aspirin", smiles: "...", chembl_id: "CHEMBL25"})
CREATE (:Target {symbol: "COX2", uniprot_id: "P35354"})
CREATE (:Drug {name: "Aspirin"})-[:INHIBITS {affinity: 7.8}]->(:Target {symbol: "COX2"})
```

**Impact:** Zero API change. Only `GraphBackend` implementation changes.

---

## 6. ML Model Artifact Storage

### 6.1 Current Layout

```
models/
├── .gitkeep           # Empty placeholder
└── (model files)      # Added at deployment time
```

### 6.2 Supported Formats

| Format | Extension | Loader |
|--------|-----------|--------|
| scikit-learn | `.joblib` | `joblib.load()` |
| Generic pickle | `.pkl` | `pickle.load()` |
| ONNX | `.onnx` | `onnxruntime.InferenceSession()` |

### 6.3 Naming Convention

```
models/{module_name}.{extension}
```

Examples:
- `models/admet.joblib` — ADMET prediction model
- `models/binding_affinity.onnx` — GraphDTA ONNX export
- `models/bbbp_classifier.joblib` — BBBP binary classifier

### 6.4 Future: Model Registry (v4.0)

```json
{
  "model_registry": [
    {
      "name": "admet",
      "version": "1.0",
      "format": "joblib",
      "trained_on": "MoleculeNet-ESOL",
      "metrics": {"rmse": 0.58, "r2": 0.84},
      "created_at": "2026-08-01"
    }
  ]
}
```

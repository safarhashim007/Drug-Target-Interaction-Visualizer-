# OpenAPI 3.0 REST API Specification
# Drug-Target Interaction Visualizer
## Version 4.0 – AI-Powered Computational Drug Discovery Platform

**Document Version:** 4.0.0  
**Status:** Approved API Reference Specification  
**Author:** Senior API Architect & Lead Platform Engineer  
**Last Updated:** August 2026  
**Target Audience:** Frontend Engineers, SDK Developers, Integration Partners, Open-Source Contributors

---

## Executive Summary & Document Navigation

This document is the definitive **API Specification and Interface Contract** for the **Drug-Target Interaction Visualizer** platform (Version 4.0). It establishes the formal JSON/HTTP contract governing all endpoints across Molecular Intelligence, ADMET Prediction, Drug–Target Affinity Estimation, Multi-Target Virtual Screening, Molecular Docking, Biomedical Knowledge Graph Repurposing, Molecular Dynamics Simulation, and Lead Optimization (SAR).

This specification is the single source of truth for frontend clients (React/Vite single-page applications), Python/R SDK wrappers, CLI utilities, and third-party pharmaceutical software integrations.

### Table of Contents

- [1. Global API Design & Standards](#1-global-api-design--standards)
  - 1.1 Architectural Philosophy & REST Conventions
  - 1.2 Naming Standards & JSON Conventions
  - 1.3 Versioning & Backward Compatibility Guarantees
  - 1.4 Idempotency & HTTP Method Rules
  - 1.5 Rate Limiting & Quota Management
  - 1.6 Global Response Headers & Compression
- [2. Error Model & Status Codes](#2-error-model--status-codes)
  - 2.1 Standard Error Envelope
  - 2.2 HTTP Status Code Taxonomy
  - 2.3 Detailed Error Examples
- [3. Validation & Data Format Standards](#3-validation--data-format-standards)
  - 3.1 SMILES Validation Rules
  - 3.2 FASTA Sequence Validation Rules
  - 3.3 Compound Name & Target Symbol Resolution
  - 3.4 Payload Size Limits
- [4. Operational Endpoints](#4-operational-endpoints)
  - 4.1 `GET /health` — Health Check
  - 4.2 `GET /version` — Version Information
  - 4.3 `GET /profile` — Performance Profile Report
  - 4.4 `GET /metrics` — Prometheus Exposition Endpoint
- [5. Molecular Analysis Endpoints](#5-molecular-analysis-endpoints)
  - 5.1 `GET /compound` — PubChem Compound Lookup
  - 5.2 `GET /sdf` — 3D SDF Structure Retrieval
  - 5.3 `POST /analyze` — Basic Molecular Descriptors
  - 5.4 `POST /molecular-intelligence` — Full Intelligence Analysis
- [6. ADMET Prediction Endpoints](#6-admet-prediction-endpoints)
  - 6.1 `POST /predict-admet` — Unified ADMET Property Prediction
- [7. Drug–Target Interaction Endpoints](#7-drugtarget-interaction-endpoints)
  - 7.1 `POST /predict-affinity` — Drug–Target Binding Affinity Prediction
  - 7.2 `POST /screen-targets` — Multi-Target Virtual Screening
- [8. Structural Biology & Docking Endpoints](#8-structural-biology--docking-endpoints)
  - 8.1 `POST /dock-molecule` — Molecular Docking Simulation
- [9. Knowledge Graph & Repurposing Endpoints](#9-knowledge-graph--repurposing-endpoints)
  - 9.1 `POST /repurpose-drug` — AI-Assisted Drug Repurposing
  - 9.2 `GET /drug-network/{drug}` — Drug Subgraph Neighborhood
  - 9.3 `GET /disease-network/{disease}` — Disease Subgraph Neighborhood
  - 9.4 `GET /graph-statistics` — Knowledge Graph Metadata
- [10. Molecular Dynamics Endpoints](#10-molecular-dynamics-endpoints)
  - 10.1 `POST /simulate-complex` — Molecular Dynamics & Stability
- [11. Lead Optimization & SAR Endpoints](#11-lead-optimization--sar-endpoints)
  - 11.1 `POST /analyze-sar` — Structure–Activity Relationship Analysis
  - 11.2 `POST /optimize-lead` — Multi-Objective Lead Optimization
  - 11.3 `POST /suggest-bioisosteres` — Bioisosteric Replacement Engine
  - 11.4 `GET /scaffold/{compound}` — Murcko Scaffold Decomposition
- [12. Authentication & Authorization Roadmap](#12-authentication--authorization-roadmap)
  - 12.1 OAuth2 / OIDC Integration Strategy
  - 12.2 API Keys & Rate Limit Tiering
- [13. Appendix & Client Examples](#13-appendix--client-examples)
  - 13.1 Complete Python Integration Client
  - 13.2 JavaScript / Fetch Client Example

---

## 1. Global API Design & Standards

### 1.1 Architectural Philosophy & REST Conventions
The Drug-Target Interaction Visualizer API is designed in strict compliance with **RESTful Architectural Principles** and **OpenAPI 3.0 Specifications**:
- **Resource-Oriented Naming:** URIs use clear, lower-case, hyphen-separated nouns for entity resources (e.g., `/drug-network/aspirin`) and active verbs for computational pipeline execution (e.g., `/predict-admet`, `/optimize-lead`).
- **HTTP Method Semantics:** `GET` is strictly safe, idempotent, and read-only. `POST` is used for payload execution (where chemical structures or complex feature parameters are sent in request bodies).
- **Stateless Execution:** Every request carries all context necessary for processing. No server-side session cookies are required.

### 1.2 Naming Standards & JSON Conventions
- **Request/Response Keys:** All JSON object keys follow **lower_snake_case** (e.g., `target_symbol`, `binding_affinity_pkd`, `is_privileged`).
- **Data Types:** 
  - Floating-point physical properties (`mw`, `logp`, `tpsa`) are formatted as standard JSON numbers rounded to appropriate precision (typically 2 decimal places).
  - Boolean flags (`passes`, `is_privileged`, `placeholder`) are native JSON booleans (`true`/`false`).
  - Lists (`similar_compounds`, `candidates`) are native JSON arrays.
- **Null Safety:** Missing or optional fields are returned as `null` or omitted if specified by schema, never returned as sentinel strings like `"N/A"` or `"None"`.

### 1.3 Versioning & Backward Compatibility Guarantees
- **URI Versioning:** All endpoints are prefixed with `/api/v1` (e.g., `http://localhost:5000/api/v1/analyze`).
- **Backward Compatibility Contract:** Minor version upgrades (v3.0 $\rightarrow$ v3.7 $\rightarrow$ v4.0) are strictly **additive**. Existing fields, data types, and status codes will never be removed or renamed within `/api/v1`. New features add optional fields or new endpoints.

### 1.4 Idempotency & HTTP Method Rules
- `GET` endpoints (`/health`, `/scaffold/{compound}`, `/drug-network/{drug}`) are inherently idempotent.
- `POST` calculation endpoints (`/analyze`, `/predict-admet`, `/optimize-lead`) are **functionally idempotent**: given identical input parameters, they produce bit-for-bit identical JSON responses.

### 1.5 Rate Limiting & Quota Management
Rate limits are enforced by `Flask-Limiter` per client IP address. Exceeded limits return HTTP `429 Too Many Requests`.

| Endpoint Category | Default Limit | Burst Limit | Headers Returned |
|---|---|---|---|
| Read / Metadata (`/health`, `/version`) | 1000 / min | 50 / sec | `X-RateLimit-Limit`, `X-RateLimit-Remaining` |
| Standard Analysis (`/analyze`, `/predict-admet`) | 200 / min | 10 / sec | `X-RateLimit-Limit`, `X-RateLimit-Remaining` |
| Heavy Computation (`/dock-molecule`, `/simulate-complex`) | 30 / min | 2 / sec | `X-RateLimit-Limit`, `X-RateLimit-Remaining` |

### 1.6 Global Response Headers & Compression
All API responses include standard enterprise security and telemetry headers:

```http
HTTP/1.1 200 OK
Content-Type: application/json; charset=utf-8
Content-Encoding: gzip
X-Frame-Options: SAMEORIGIN
X-Content-Type-Options: nosniff
X-XSS-Protection: 1; mode=block
Access-Control-Allow-Origin: *
X-RateLimit-Limit: 200
X-RateLimit-Remaining: 199
X-Trace-ID: 4bf92f3577b34da6a3ce929d0e0e4736
```

---

## 2. Error Model & Status Codes

### 2.1 Standard Error Envelope
All error responses return a standardized, structured JSON payload:

```json
{
  "error": "InvalidSmilesError",
  "message": "SMILES string 'C1CC(C' could not be parsed by RDKit sanitization",
  "status_code": 422,
  "timestamp": "2026-08-05T00:00:00Z"
}
```

### 2.2 HTTP Status Code Taxonomy

| Code | Status Name | Trigger Condition |
|---|---|---|
| **200** | OK | Successful calculation or data retrieval |
| **400** | Bad Request | Missing required body, invalid JSON syntax, empty parameters |
| **404** | Not Found | Resource or route does not exist (e.g. unknown compound name) |
| **413** | Payload Too Large | Body size exceeds `MAX_PAYLOAD_SIZE` (default 2MB) |
| **422** | Unprocessable Entity | Semantically invalid SMILES or FASTA sequence |
| **429** | Too Many Requests | Rate limit quota exceeded |
| **500** | Internal Server Error | Unhandled backend exception |
| **502** | Bad Gateway | External upstream failure (e.g. PubChem API timeout) |

### 2.3 Detailed Error Examples

#### 422 Unprocessable Entity (Invalid SMILES)
```json
{
  "error": "InvalidSmilesError",
  "message": "SMILES string 'CC(=O)OXXXX' contains unparseable atom tokens",
  "status_code": 422,
  "timestamp": "2026-08-05T00:00:00Z"
}
```

#### 429 Too Many Requests
```json
{
  "error": "RateLimitExceeded",
  "message": "Rate limit exceeded: 200 per 1 minute",
  "status_code": 429,
  "timestamp": "2026-08-05T00:00:00Z"
}
```

---

## 3. Validation & Data Format Standards

### 3.1 SMILES Validation Rules
- **Length Constraint:** Max 500 characters (`MAX_SMILES_LENGTH`).
- **Sanitization:** String is sanitized via RDKit `Chem.MolFromSmiles(smiles)`.
- **Allowed Formats:** Canonical SMILES, Isomeric SMILES, Kekule SMILES.

### 3.2 FASTA Sequence Validation Rules
- **Length Constraint:** Minimum 10 residues, Maximum 5,000 residues.
- **Alphabet Constraint:** Uppercase 20 standard IUPAC single-letter amino acid codes (`A, C, D, E, F, G, H, I, K, L, M, N, P, Q, R, S, T, V, W, Y`). Non-standard codes (`X, B, Z`) raise `ValidationError`.

### 3.3 Compound Name & Target Symbol Resolution
- **Compound Lookup:** Resolved via internal `DrugDatabase` first; falls back to PubChem REST API.
- **Target Symbol:** Matched against the curated 50-target panel (`EGFR`, `BRAF`, `COX2`, `ACE2`, etc.).

### 3.4 Payload Size Limits
Enforced at WSGI ingress: max `2,097,152 bytes` (2MB). Payloads exceeding this limit return HTTP `413 Payload Too Large`.

---

## 4. Operational Endpoints

### 4.1 GET /health
- **Purpose:** System health and liveness probe.
- **HTTP Method:** `GET`
- **URL:** `/api/v1/health`
- **Request Parameters:** None

#### Response (200 OK)
```json
{
  "status": "healthy",
  "version": "3.7.0",
  "timestamp": "2026-08-05T00:00:00Z"
}
```

---

### 4.2 GET /version
- **Purpose:** Returns API name, release version, and build metadata.
- **HTTP Method:** `GET`
- **URL:** `/api/v1/version`

#### Response (200 OK)
```json
{
  "name": "Drug-Target Interaction Visualizer",
  "version": "3.7.0",
  "api_prefix": "v1",
  "build": "production"
}
```

---

### 4.3 GET /profile
- **Purpose:** Performance profiler timings report.
- **HTTP Method:** `GET`
- **URL:** `/api/v1/profile`

#### Response (200 OK)
```json
{
  "predict_admet": {
    "count": 14,
    "total_sec": 0.42,
    "avg_ms": 30.0,
    "min_ms": 12.1,
    "max_ms": 84.5,
    "p95_ms": 78.0
  }
}
```

---

### 4.4 GET /metrics
- **Purpose:** Prometheus metrics exposition endpoint.
- **HTTP Method:** `GET`
- **URL:** `/metrics` (Root level)
- **Response Format:** `text/plain` exposition format.

---

## 5. Molecular Analysis Endpoints

### 5.1 GET /compound
- **Purpose:** Resolve a compound by name from PubChem.
- **HTTP Method:** `GET`
- **URL:** `/api/v1/compound?q={name}`

#### Response (200 OK)
```json
{
  "cid": "2244",
  "name": "Aspirin",
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "formula": "C9H8O4",
  "mw": 180.16,
  "inchi": "InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)",
  "synonyms": ["Aspirin", "Acetylsalicylic acid", "ASA"]
}
```

---

### 5.2 GET /sdf
- **Purpose:** Download 3D SDF structure from PubChem.
- **HTTP Method:** `GET`
- **URL:** `/api/v1/sdf?cid={cid}`
- **Response Format:** `text/plain` SDF payload.

---

### 5.3 POST /analyze
- **Purpose:** Calculates physicochemical descriptors and drug-likeness filters.
- **HTTP Method:** `POST`
- **URL:** `/api/v1/analyze`

#### Request Body
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"
}
```

#### Response (200 OK)
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "descriptors": {
    "mw": 180.16,
    "logp": 1.19,
    "tpsa": 63.6,
    "hbd": 0,
    "hba": 4,
    "rot_bonds": 3,
    "aromatic_rings": 1,
    "frac_csp3": 0.11,
    "heavy_atoms": 13,
    "ring_count": 1
  },
  "drug_likeness": {
    "lipinski": {"passes": true, "violations": 0},
    "veber": {"passes": true, "violations": 0},
    "ghose": {"passes": false, "violations": 1},
    "qed": 0.55
  },
  "functional_groups": ["Ester", "Carboxylic Acid", "Aromatic Ring"]
}
```

---

### 5.4 POST /molecular-intelligence
- **Purpose:** Complete molecular intelligence analysis including similarity search and AI summary.
- **HTTP Method:** `POST`
- **URL:** `/api/v1/molecular-intelligence`

#### Request Body
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"
}
```

#### Response (200 OK)
```json
{
  "descriptors": { "mw": 180.16, "logp": 1.19, "tpsa": 63.6, "hbd": 0, "hba": 4, "rot_bonds": 3 },
  "drug_likeness": { "lipinski": {"passes": true, "violations": 0}, "qed": 0.55 },
  "functional_groups": ["Ester", "Carboxylic Acid", "Aromatic Ring"],
  "similar_compounds": [
    {
      "name": "Ibuprofen",
      "similarity": 0.38,
      "mw": 206.28,
      "logp": 3.5
    }
  ],
  "ai_summary": "This compound is an aromatic ester with favorable drug-like properties..."
}
```

---

## 6. ADMET Prediction Endpoints

### 6.1 POST /predict-admet
- **Purpose:** Predicts aqueous solubility, BBB permeability, HIA, Ames mutagenicity, hERG liability, and oral bioavailability.
- **HTTP Method:** `POST`
- **URL:** `/api/v1/predict-admet`

#### Request Body
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"
}
```

#### Response (200 OK)
```json
{
  "predictions": {
    "solubility": {
      "logs": -2.25,
      "unit": "log mol/L",
      "classification": "Soluble",
      "model_type": "esol_formula",
      "confidence": 0.85
    },
    "bbb": {
      "prediction": "BBB-",
      "classification": "Low CNS Penetration",
      "model_type": "heuristic_placeholder",
      "confidence": 0.82
    },
    "hia": {
      "prediction": "High",
      "classification": "High Intestinal Absorption",
      "model_type": "heuristic_placeholder",
      "confidence": 0.88
    },
    "ames": {
      "prediction": "Non-toxic",
      "classification": "Non-Mutagenic",
      "model_type": "smarts_alerts",
      "confidence": 0.90
    },
    "herg": {
      "prediction": "No Risk",
      "classification": "Low Cardiotoxicity Risk",
      "model_type": "heuristic_placeholder",
      "confidence": 0.85
    },
    "bioavailability": {
      "percentage": 85,
      "confidence": 0.88
    }
  },
  "summary": "This molecule demonstrates high predicted intestinal absorption..."
}
```

---

## 7. Drug–Target Interaction Endpoints

### 7.1 POST /predict-affinity
- **Purpose:** Predicts drug-target binding affinity (pKd) and binding probability.
- **HTTP Method:** `POST`
- **URL:** `/api/v1/predict-affinity`

#### Request Body
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "target_symbol": "EGFR"
}
```

#### Response (200 OK)
```json
{
  "protein": {
    "symbol": "EGFR",
    "name": "Epidermal Growth Factor Receptor",
    "uniprot_id": "P00533",
    "family": "Kinase"
  },
  "molecule": {
    "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
    "mw": 180.16,
    "logp": 1.19
  },
  "interaction": {
    "feature_vector_dim": 1172,
    "hydrophobic_match": true,
    "charge_complementarity": true
  },
  "prediction": {
    "affinity_pkd": 6.8,
    "binding_probability": 0.72,
    "classification": "Moderate Binder",
    "model_type": "heuristic_placeholder",
    "confidence": 0.78
  },
  "summary": "Predicted binding affinity pKd = 6.8 against EGFR."
}
```

---

### 7.2 POST /screen-targets
- **Purpose:** Screens a molecule against the curated 50-target human protein panel.
- **HTTP Method:** `POST`
- **URL:** `/api/v1/screen-targets`

#### Request Body
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "top_n": 5,
  "format": "json"
}
```

#### Response (200 OK)
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "top_targets": [
    {
      "rank": 1,
      "symbol": "COX2",
      "full_name": "Prostaglandin G/H synthase 2",
      "uniprot_id": "P35354",
      "family": "Oxidoreductase",
      "affinity": 7.8,
      "probability": 0.91,
      "classification": "Strong Binder"
    }
  ],
  "polypharmacology_summary": "High target selectivity towards COX2 oxidoreductase...",
  "total_screened": 50
}
```

---

## 8. Structural Biology & Docking Endpoints

### 8.1 POST /dock-molecule
- **Purpose:** Molecular docking simulation, grid box generation, and pose interaction analysis.
- **HTTP Method:** `POST`
- **URL:** `/api/v1/dock-molecule`

#### Request Body
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "target_symbol": "EGFR",
  "engine": "vina"
}
```

#### Response (200 OK)
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "target": {
    "symbol": "EGFR",
    "pdb_id": "1IVO"
  },
  "docking": {
    "engine": "AutoDock Vina (Placeholder)",
    "placeholder": true,
    "best_pose": {
      "binding_energy_kcal": -8.4,
      "rmsd_lb": 0.0,
      "rmsd_ub": 1.8
    },
    "binding_site": {
      "center_x": 22.4,
      "center_y": 4.1,
      "center_z": 53.2
    }
  },
  "pose_analysis": {
    "hydrogen_bonds": [
      {"residue": "MET793", "distance_angstrom": 2.8}
    ]
  },
  "summary": "Docking complete with best energy -8.4 kcal/mol."
}
```

---

## 9. Knowledge Graph & Repurposing Endpoints

### 9.1 POST /repurpose-drug
- **Purpose:** AI-assisted drug repurposing via multi-vector evidence graph ensemble.
- **HTTP Method:** `POST`
- **URL:** `/api/v1/repurpose-drug`

#### Request Body
```json
{
  "drug_input": "Aspirin",
  "top_n": 5
}
```

#### Response (200 OK)
```json
{
  "drug": {
    "name": "Aspirin",
    "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
    "mechanism": "COX-1/COX-2 inhibitor",
    "approved": true
  },
  "candidate_diseases": [
    {
      "rank": 1,
      "name": "Colorectal Cancer",
      "ontology_id": "DOID:9256",
      "confidence": 0.84,
      "evidence_score": 0.79,
      "targets": ["COX2"],
      "pathways": ["Prostaglandin Synthesis"]
    }
  ],
  "summary": "Aspirin demonstrates strong repurposing confidence for Colorectal Cancer..."
}
```

---

### 9.2 GET /drug-network/{drug}
- **Purpose:** Retrieve Cytoscape.js sub-network for a drug entity.
- **HTTP Method:** `GET`
- **URL:** `/api/v1/drug-network/{drug}`

#### Response (200 OK)
```json
{
  "elements": {
    "nodes": [
      {"data": {"id": "DRUG:Aspirin", "label": "Aspirin", "type": "Drug"}}
    ],
    "edges": [
      {"data": {"source": "DRUG:Aspirin", "target": "TARGET:COX2", "label": "INHIBITS"}}
    ]
  }
}
```

---

### 9.3 GET /disease-network/{disease}
- **Purpose:** Retrieve Cytoscape.js sub-network for a disease entity.
- **HTTP Method:** `GET`
- **URL:** `/api/v1/disease-network/{disease}`

---

### 9.4 GET /graph-statistics
- **Purpose:** Knowledge graph metadata and node/edge count totals.
- **HTTP Method:** `GET`
- **URL:** `/api/v1/graph-statistics`

#### Response (200 OK)
```json
{
  "total_nodes": 384,
  "total_edges": 1247,
  "node_type_counts": {
    "Drug": 30,
    "Target": 50,
    "Disease": 20,
    "Pathway": 40,
    "ClinicalTrial": 144
  },
  "graph_version": "3.5.0"
}
```

---

## 10. Molecular Dynamics Endpoints

### 10.1 POST /simulate-complex
- **Purpose:** Molecular dynamics simulation, trajectory analysis, MM/GBSA free energy, and stability rating.
- **HTTP Method:** `POST`
- **URL:** `/api/v1/simulate-complex`

#### Request Body
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "target_symbol": "EGFR",
  "simulation_time_ns": 10.0,
  "engine": "openmm"
}
```

#### Response (200 OK)
```json
{
  "job_id": "sim-abc123",
  "simulation": {
    "engine": "DeterministicSimulationEngine",
    "placeholder": true,
    "simulation_time_ns": 10.0,
    "frames": 100
  },
  "trajectory": {
    "mean_rmsd": 1.82,
    "max_rmsd": 3.41,
    "mean_rg": 8.93,
    "hbond_persistence": 0.72
  },
  "energies": {
    "mmgbsa": {
      "delta_g_bind_kcal": -9.2
    }
  },
  "stability": {
    "score": 0.78,
    "classification": "Stable"
  },
  "summary": "Simulation complete. Complex demonstrates stable binding trajectory."
}
```

---

## 11. Lead Optimization & SAR Endpoints

### 11.1 POST /analyze-sar
- **Purpose:** Activity cliffs detection, SAR trend correlation, and functional group contribution.
- **HTTP Method:** `POST`
- **URL:** `/api/v1/analyze-sar`

#### Request Body
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "target_symbol": "EGFR"
}
```

#### Response (200 OK)
```json
{
  "query_smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "reference_count": 5,
  "activity_cliffs": [
    {
      "name_b": "Gefitinib",
      "tanimoto_similarity": 0.41,
      "pkd_delta": 2.6,
      "cliff_type": "Potency Cliff"
    }
  ],
  "sar_trends": [
    {
      "descriptor": "logp",
      "trend_direction": "positive",
      "correlation_pearson": 0.62,
      "interpretation": "Higher lipophilicity correlates with increased binding."
    }
  ],
  "optimization_vectors": [
    "Reduce molecular weight (currently > 500 Da)",
    "Lower lipophilicity (LogP > 4.5)"
  ],
  "summary": "SAR analysis identified 5 reference analogs..."
}
```

---

### 11.2 POST /optimize-lead
- **Purpose:** Multi-objective lead optimization and Pareto candidate ranking.
- **HTTP Method:** `POST`
- **URL:** `/api/v1/optimize-lead`

#### Request Body
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "target_symbol": "EGFR",
  "top_n": 10
}
```

#### Response (200 OK)
```json
{
  "baseline": {
    "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
    "total_score": 0.68,
    "classification": "Good"
  },
  "candidates": [
    {
      "rank": 1,
      "smiles": "O=C(O)c1ccccc1OC(=O)CF",
      "transformation": "H → F",
      "total_score": 0.76,
      "delta_score": 0.08,
      "pareto_optimal": true
    }
  ],
  "recommendations": [
    {
      "category": "Molecular Weight",
      "priority": "High",
      "recommendation": "Reduce molecular weight..."
    }
  ],
  "summary": "Lead optimization completed..."
}
```

---

### 11.3 POST /suggest-bioisosteres
- **Purpose:** Functional group bioisosteric replacement suggestions.
- **HTTP Method:** `POST`
- **URL:** `/api/v1/suggest-bioisosteres`

#### Request Body
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"
}
```

#### Response (200 OK)
```json
{
  "query_smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "detected_groups": ["Carboxylic Acid", "Ester", "Aromatic Ring"],
  "suggestions": [
    {
      "original_group": "Carboxylic Acid (-COOH)",
      "replacement": "Tetrazole",
      "expected_potency_impact": "Maintained",
      "expected_logp_delta": -0.5,
      "confidence": 0.88
    }
  ],
  "summary": "Generated 5 bioisosteric replacement suggestions..."
}
```

---

### 11.4 GET /scaffold/{compound}
- **Purpose:** Murcko scaffold extraction and generic framework analysis.
- **HTTP Method:** `GET`
- **URL:** `/api/v1/scaffold/{compound}` (Accepts drug name or URL-encoded SMILES)

#### Response (200 OK)
```json
{
  "query": "Aspirin",
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "murcko_scaffold": {
    "scaffold_smiles": "c1ccccc1",
    "atom_count": 6,
    "ring_count": 1,
    "is_privileged": true,
    "privilege_rationale": "Benzene — ubiquitous privileged scaffold..."
  },
  "generic_scaffold": "C1CCCCC1",
  "ring_systems": ["Benzene"],
  "scaffold_frequency": 12
}
```

---

## 12. Authentication & Authorization Roadmap

### 12.1 OAuth2 / OIDC Integration Strategy
Planned v4.5 security upgrade: JWT Bearer Token validation via `Authorization: Bearer <token>` HTTP header.

### 12.2 API Keys & Rate Limit Tiering
- **Anonymous:** 200 requests / minute
- **Developer API Key:** 2,000 requests / minute
- **Enterprise Partner Key:** 10,000 requests / minute

---

## 13. Appendix & Client Examples

### 13.1 Complete Python Integration Client

```python
import requests

BASE_URL = "http://localhost:5000/api/v1"

def analyze_and_optimize(smiles: str, target: str = "EGFR"):
    # 1. ADMET Prediction
    admet_resp = requests.post(f"{BASE_URL}/predict-admet", json={"smiles": smiles})
    admet_data = admet_resp.json()
    print("ADMET Summary:", admet_data["summary"])

    # 2. Lead Optimization
    opt_resp = requests.post(f"{BASE_URL}/optimize-lead", json={"smiles": smiles, "target_symbol": target})
    opt_data = opt_resp.json()
    print("Top Candidate:", opt_data["candidates"][0]["smiles"])

if __name__ == "__main__":
    analyze_and_optimize("CC(=O)OC1=CC=CC=C1C(=O)O")
```

### 13.2 JavaScript / Fetch Client Example

```javascript
async function fetchBioisosteres(smiles) {
  const response = await fetch('http://localhost:5000/api/v1/suggest-bioisosteres', {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ smiles: smiles })
  });
  const data = await response.json();
  console.log('Suggestions:', data.suggestions);
}
```

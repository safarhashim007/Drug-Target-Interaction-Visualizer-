# Complete API Reference — v1.0.0

## Core Analysis Endpoints

### 1. Execute Copilot Master Workflow
`POST /api/v1/copilot/run`

#### Request Body:
```json
{
  "smiles_or_name": "Aspirin",
  "target_symbol": "EGFR",
  "async_mode": false
}
```

#### Response Body (`200 OK`):
```json
{
  "workflow_id": "wf_1a2b3c4d",
  "status": "Completed",
  "descriptors": { "mw": 180.16, "logp": 1.19, "tpsa": 63.6 },
  "admet": { "predictions": { "solubility": { "logs": -2.1 } } },
  "binding_affinity": { "prediction": { "affinity_pkd": 7.4 } },
  "docking": { "docking": { "best_pose": { "binding_energy_kcal": -6.8 } } },
  "recommendations": [...],
  "explanations": [...]
}
```

---

### 2. Predict ADMET Pharmacokinetics
`POST /api/v1/predict-admet`

#### Request Body:
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"
}
```

---

### 3. Predict Drug-Target Binding Affinity
`POST /api/v1/predict-affinity`

#### Request Body:
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "target_fasta": ">P00533|EGFR\nMRPSGTAGAALLALLAALCP..."
}
```

---

### 4. Multi-Target Virtual Screening
`POST /api/v1/virtual-screening`

#### Request Body:
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "top_n": 10
}
```

---

### 5. Execute 3D Molecular Docking
`POST /api/v1/docking`

#### Request Body:
```json
{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "target_symbol_or_pdb": "EGFR",
  "engine_type": "vina"
}
```

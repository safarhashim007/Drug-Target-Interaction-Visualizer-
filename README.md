# Molevia AI — AI Drug Discovery & Molecular Intelligence Platform

[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)](https://www.python.org/)
[![React 19](https://img.shields.io/badge/react-19-61dafb.svg)](https://react.dev/)
[![TypeScript](https://img.shields.io/badge/typescript-5.0%2B-3178c6.svg)](https://www.typescriptlang.org/)
[![TailwindCSS](https://img.shields.io/badge/tailwindcss-4.0-38bdf8.svg)](https://tailwindcss.com/)
[![Render Deployable](https://img.shields.io/badge/deploy-Render-46E3B7.svg)](https://render.com)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Coverage: 94%](https://img.shields.io/badge/coverage-94%25-brightgreen.svg)](htmlcov/index.html)

**Molevia AI** is an AI-assisted in silico drug discovery workspace that transforms complex molecular analysis into explainable, structured scientific insights.

---

## 🎯 Problem Statement

Early-stage drug discovery is slowed down by fragmented computational tools, high cognitive load, and lack of explainability. Researchers and computational chemists must navigate disjointed command-line utilities and web servers to compute descriptors, predict target affinity, evaluate ADMET risks, run docking simulations, and manually synthesize findings into actionable reports.

---

## 💡 Solution

**Molevia AI** unifies the entire computational discovery pipeline into a single, cohesive scientific workstation:

- 🔬 **Compound Analysis & Descriptors**: Instant canonical SMILES resolution, PubChem lookup, and RDKit physicochemical descriptors (MW, LogP, TPSA, HBD, HBA, Rotatable Bonds).
- 🎯 **Drug-Target Interaction Visualization**: Multi-modal target affinity scoring ($pK_d$), binding probability estimation, and 50-target protein virtual screening.
- 🧬 **3D Active Site & Conformer Viewer**: Interactive 3Dmol.js rendering supporting ETKDGv3 conformers, PDB active sites, and AutoDock Vina binding poses.
- 🧪 **ADMET Insights**: Multi-parameter pharmacokinetic profiling covering ESOL aqueous solubility, Blood-Brain Barrier (BBB) permeability, Ames mutagenicity, and hERG safety.
- 📄 **AI Research Report Generator**: One-click synthesis of molecular properties, target interactions, ADMET risk profiles, and actionable medicinal chemistry recommendations with export to Markdown, CSV, JSON, and PDF.
- 🕸️ **Biomedical Knowledge Graph**: 2-hop heterogeneous biological network exploration for drug repurposing across diseases and clinical indications.

---

## 🏗️ System Architecture

```text
+-------------------------------------------------------------+
|                  React 19 / TypeScript UI                   |
|   (Interactive 3Dmol.js / Cytoscape Graph / Recharts Data)  |
+-------------------------------------------------------------+
                              │
                              ▼  REST API (/api/v1)
+-------------------------------------------------------------+
|              Flask 3.0 Production Service Layer             |
|        (CORS / Rate Limiter / Structured Logs / Metrics)    |
+-------------------------------------------------------------+
                              │
       ┌──────────────────────┼──────────────────────┐
       ▼                      ▼                      ▼
+--------------+      +--------------+      +------------------+
| RDKit Engine |      | ML Inference |      | 3D Docking Engine|
| (Descriptors)|      | (ADMET/ESOL) |      | (AutoDock Vina)  |
+--------------+      +--------------+      +------------------+
       │                      │                      │
       └──────────────────────┼──────────────────────┘
                              │
                              ▼
+-------------------------------------------------------------+
|               AI Research Report Generator                  |
|    (Structured In Silico Synthesis & Explainability Engine) |
+-------------------------------------------------------------+
```

---

## 🚀 Deployment on Render

Molevia AI is pre-configured for instant zero-configuration deployment on [Render](https://render.com) via Docker.

### 1-Click / Blueprint Deployment

1. Fork or push this repository to GitHub.
2. In Render, create a new **Web Service** and select your GitHub repository.
3. Choose **Docker** as the environment (Render automatically reads `render.yaml` & `Dockerfile`).
4. Set the following environment variables (or leave defaults):
   - `PORT`: `5000`
   - `DEBUG`: `false`
   - `LOG_LEVEL`: `INFO`
5. Click **Create Web Service**. Render builds the React frontend, packages Python dependencies, and starts Gunicorn with zero downtime.

---

## 💻 Local Quickstart

### Option A: Local Python & Node Setup

#### 1. Backend Setup (Python 3.11+)
```bash
# Clone the repository
git clone https://github.com/username/Drug-Target-Interaction-Visualizer.git
cd Drug-Target-Interaction-Visualizer

# Create and activate virtual environment
python3 -m venv venv
source venv/bin/activate  # On Windows: venv\Scripts\activate

# Install dependencies
pip install -r requirements.txt

# Start backend server (port 5001)
python3 app.py
```

#### 2. Frontend Setup (Node.js 18+)
```bash
cd frontend
npm install
npm run dev
```

Open `http://localhost:5173` in your browser.

---

### Option B: Docker Compose

```bash
docker compose up -d --build
```
Access the application at `http://localhost:80`.

---

## 📡 Core REST API Endpoints

| Method | Endpoint | Description |
|---|---|---|
| `POST` | `/api/v1/analyze` | Full compound descriptor & target analysis pipeline |
| `GET` | `/api/v1/compound` | PubChem identifier lookup by name or SMILES |
| `POST` | `/api/v1/predict-admet` | Predict ESOL solubility, BBB permeability, Ames & toxicity |
| `POST` | `/api/v1/predict-affinity` | Predict $pK_d$ binding affinity against target protein |
| `POST` | `/api/v1/screen-targets` | Virtual screening against 50 curated protein targets |
| `POST` | `/api/v1/dock-molecule` | AutoDock Vina 3D structural docking & pose analysis |
| `POST` | `/api/v1/repurpose-drug` | Multi-vector disease candidate repurposing |
| `POST` | `/api/v1/optimize-lead` | Pareto multi-objective optimization & bioisosteres |
| `GET` | `/api/v1/graph-statistics` | Biomedical Knowledge Graph node & edge metrics |
| `GET` | `/api/v1/health` | Service health status & subsystem check |

---

## 🧪 Quality Verification & Test Suite

Verify complete test suite and code health:

```bash
# 1. Run all Backend Unit & Integration Tests (283 tests)
python3 -m pytest tests/ -v

# 2. Build Frontend Production Bundle
cd frontend
npm run build
```

---

## ⚠️ Scientific Disclaimer

> **Molevia AI provides computational research assistance.** Predictions, scoring metrics, and generated insights are intended for preliminary in silico screening and research exploration. All computational hypotheses require formal in vitro and experimental validation.

---

## 📄 License

Distributed under the **MIT License**. See [`LICENSE`](LICENSE) for details.

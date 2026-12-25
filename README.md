# Molevia AI — Evidence-Aware Molecular Prioritization Workspace

[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)](https://www.python.org/)
[![React 19](https://img.shields.io/badge/react-19-61dafb.svg)](https://react.dev/)
[![TypeScript](https://img.shields.io/badge/typescript-5.0%2B-3178c6.svg)](https://www.typescriptlang.org/)
[![TailwindCSS](https://img.shields.io/badge/tailwindcss-4.0-38bdf8.svg)](https://tailwindcss.com/)
[![Render Deployable](https://img.shields.io/badge/deploy-Render-46E3B7.svg)](https://render.com)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

**Molevia AI** is an evidence-aware molecular prioritization workspace for organising descriptors, public-source context, 3D visualisation and transparent exploratory rules. It is not a substitute for experimentally validated affinity, docking, ADMET or selectivity evidence.

> **Research-beta status.** Molevia supports transparent hypothesis prioritisation and demonstration workflows. Its affinity research baseline is not loaded in the app, native Vina/GNINA execution is not bundled, and all computational outputs require expert and experimental review. See [product readiness](docs/FINAL_PRODUCT_READINESS.md).

---

## 🎯 Problem Statement

Early-stage drug discovery is slowed down by fragmented computational tools, high cognitive load, and lack of explainability. Researchers and computational chemists must navigate disjointed command-line utilities and web servers to compute descriptors, predict target affinity, evaluate ADMET risks, run docking simulations, and manually synthesize findings into actionable reports.

---

## 💡 Solution

**Molevia AI** unifies the entire computational discovery pipeline into a single, cohesive scientific workstation:

- 🔬 **Compound Analysis & Descriptors**: Instant canonical SMILES resolution, PubChem lookup, and RDKit physicochemical descriptors (MW, LogP, TPSA, HBD, HBA, Rotatable Bonds).
- 🎯 **Compound–Target Screening Signals**: Transparent descriptor-based comparisons and curated-target exploration for hypothesis review.
- 🧬 **3D Active Site & Conformer Viewer**: Interactive 3Dmol.js rendering of RDKit conformers and PDB-derived receptor context. Native docking is not bundled or executed.
- 🧪 **Exploratory ADMET Flags**: ESOL and medicinal-chemistry rule-based screens, labelled with their method and limitations.
- 📄 **Research Report Generator**: One-click synthesis of molecular properties, source context and exploratory-screening outputs, with export to Markdown, CSV, JSON and PDF.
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
| RDKit Engine |      | Rule Screens |      | 3D Context Viewer|
| (Descriptors)|      | (ADMET/ESOL) |      | (No native docking)|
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

Molevia AI includes configuration for deployment on [Render](https://render.com) via Docker. Authentication settings must be provisioned before startup.

### Deployment configuration

The repository includes Render/Docker configuration. A live deployment has not
been verified as part of the research-beta release.

1. Fork or push this repository to GitHub.
2. In Render, create a new **Web Service** and select your GitHub repository.
3. Choose **Docker** as the environment (Render automatically reads `render.yaml` & `Dockerfile`).
4. Provision the required environment variables (never commit the values):
   - `SECRET_KEY`: generate a fresh random value (at least 32 characters).
   - `AUTH_DEMO_USERNAME`: choose a unique username.
   - `AUTH_DEMO_PASSWORD`: choose a unique password of at least 12 characters, different from the username.
   - `PORT`: `5000`
   - `DEBUG`: `false`
   - `LOG_LEVEL`: `INFO`
5. Click **Create Web Service**. Render builds the React frontend, packages Python dependencies, and starts Gunicorn after configuration is supplied.

---

## 💻 Local Quickstart

### Option A: Local Python & Node Setup

#### 1. Backend Setup (Python 3.11+)
```bash
# Clone the repository
git clone https://github.com/safarhashim007/Drug-Target-Interaction-Visualizer-.git
cd Drug-Target-Interaction-Visualizer-

# Create and activate virtual environment
python3 -m venv venv
source venv/bin/activate  # On Windows: venv\Scripts\activate

# Install dependencies
pip install -r requirements.txt

# Copy the environment template, then fill the three required values in .env
cp .env.example .env
# Generate a fresh secret with: python -c "import secrets; print(secrets.token_hex(32))"
# Edit .env locally before continuing; do not commit it.
set -a
source .env
set +a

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

Create and populate `.env` as above before starting Compose. Existing deployments must rotate all previously exposed credentials and the session signing key; reusing them is unsafe. Rotating the signing key invalidates existing sessions.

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
| `POST` | `/api/v1/predict-admet` | Return labelled exploratory ADMET screening flags |
| `POST` | `/api/v1/predict-affinity` | Return an exploratory compound–target screening signal |
| `POST` | `/api/v1/screen-targets` | Explore a curated protein-target panel with method limitations |
| `POST` | `/api/v1/dock-molecule` | Prepare a 3D viewer context and empirical reference score; no native docking |
| `POST` | `/api/v1/repurpose-drug` | Multi-vector disease candidate repurposing |
| `POST` | `/api/v1/optimize-lead` | Pareto multi-objective optimization & bioisosteres |
| `GET` | `/api/v1/graph-statistics` | Biomedical Knowledge Graph node & edge metrics |
| `GET` | `/api/v1/health` | Service health status & subsystem check |

---

## 🧪 Quality Verification & Test Suite

Verify complete test suite and code health:

```bash
# 1. Run all backend unit and integration tests
python3 -m pytest tests/ -v

# 2. Build Frontend Production Bundle
cd frontend
npm run build
```

---

## ⚠️ Scientific Disclaimer

> **Molevia AI provides computational research assistance.** Predictions, scoring metrics, and generated insights are intended for preliminary in silico screening and research exploration. All computational hypotheses require formal in vitro and experimental validation.

For the current real-data baseline, exact held-out metrics, source provenance and
release gates, see [the readiness report](docs/FINAL_PRODUCT_READINESS.md) and
[the affinity baseline report](validation/REAL_AFFINITY_BASELINE_REPORT.md).

---

## 📄 License

Distributed under the **MIT License**. See [`LICENSE`](LICENSE) for details.

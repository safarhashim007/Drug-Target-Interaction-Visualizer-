# Drug-Target Interaction Visualizer v1.0.0

[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)](https://www.python.org/)
[![React 19](https://img.shields.io/badge/react-19-61dafb.svg)](https://react.dev/)
[![TypeScript](https://img.shields.io/badge/typescript-5.0%2B-3178c6.svg)](https://www.typescriptlang.org/)
[![TailwindCSS](https://img.shields.io/badge/tailwindcss-4.0-38bdf8.svg)](https://tailwindcss.com/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Coverage: 94%](https://img.shields.io/badge/coverage-94%25-brightgreen.svg)](htmlcov/index.html)

**Drug-Target Interaction Visualizer v1.0.0** is an enterprise-grade AI-powered computational drug discovery platform and research workspace. Built for computational chemists, medicinal chemists, and drug discovery teams, it combines machine learning inference, 3D structural docking, multi-target virtual screening, biomedical knowledge graphs, lead optimization, and an autonomous AI Copilot into a unified SaaS experience.

---

## 🌟 Key Features

- 🤖 **AI Drug Discovery Copilot**: Autonomous 14-step computational workflow orchestrator that processes a Drug Name or SMILES string and executes the complete discovery pipeline in seconds.
- 💬 **Intelligent Research Assistant**: Un-hallucinated natural language Q&A engine backed by deterministic computational context.
- 💊 **Molecular Intelligence & Descriptors**: RDKit-driven physicochemical descriptor calculation, Lipinski / Veber / Ghose rule filters, functional group detection, and QED drug-likeness.
- 🧪 **ADMET Machine Learning Engine**: MoleculeNet Random Forest classifiers and regressors predicting ESOL aqueous solubility, Blood-Brain Barrier (BBB) permeability, Ames mutagenicity, and toxicity liabilities.
- 🎯 **Target Affinity & Virtual Screening**: DeepDTA affinity predictor ($pK_d$) and 50-target protein panel virtual screening engine with parallel multi-target scoring.
- 🧬 **3D Molecular Docking**: AutoDock Vina engine integration with ETKDGv3 3D conformer generation, receptor preparation, grid box optimization, pose interaction analysis, and 3Dmol.js rendering.
- 🕸️ **Biomedical Knowledge Graph**: Heterogeneous biological graph search exploring 2-hop drug-target-disease-pathway networks for multi-vector drug repurposing.
- ⚡ **Lead Optimization & SAR Mining**: Matched Molecular Pair (MMP) analysis, bioisosteric replacement suggestions, and multi-objective Pareto optimization.
- 📁 **Research Workspace & Scientific Report Builder**: Thread-safe project portfolio manager, side-by-side compound comparison solver, and automated Markdown publication report builder.
- 📊 **Enterprise MLOps & Observability**: Dataset versioning with SHA256 checksums, experiment tracking, drift detection, Prometheus metrics telemetry (`/metrics`), and OpenTelemetry tracing.

---

## 🏗️ System Architecture

```text
                                +-----------------------------------+
                                |     React 19 / TypeScript UI      |
                                |     (3Dmol.js / Cytoscape / Recharts)|
                                +-----------------------------------+
                                                  │
                                                  ▼ REST API (/api/v1)
                                +-----------------------------------+
                                |      Flask Service Layer          |
                                +-----------------------------------+
                                                  │
       ┌───────────────────────────────┬──────────┴────────────────────┬──────────────────────────────┐
       ▼                               ▼                               ▼                              ▼
[Copilot Orchestrator]        [AI Inference & ML]            [3D Docking & Receptor]        [Knowledge Graph Engine]
(copilot/orchestrator.py)     (MoleculeNet / ESOL / BBB)     (AutoDock Vina / 3Dmol.js)     (InMemory Graph / Repurposing)
       │                               │                               │                              │
       └───────────────────────────────┴──────────┬────────────────────┴──────────────────────────────┘
                                                  │
                                                  ▼
                                +-----------------------------------+
                                |  Hybrid Cache & Project Manager   |
                                |   (Redis / In-Memory Fallback)    |
                                +-----------------------------------+
```

---

## 🚀 Quick Start

### Option 1: Docker Compose (Recommended)

Run the full platform stack (Backend, Frontend, Redis, Nginx, Prometheus) with a single command:

```bash
docker compose up -d --build
```

Access the applications:
- **Frontend Dashboard**: `http://localhost:80`
- **Backend REST API**: `http://localhost:5000/api/v1`
- **Prometheus Metrics**: `http://localhost:5000/metrics`

---

### Option 2: Local Development Setup

#### Backend Setup (Python 3.11+)

```bash
# 1. Clone repository
git clone https://github.com/username/Drug-Target-Interaction-Visualizer.git
cd Drug-Target-Interaction-Visualizer

# 2. Create virtual environment
python3 -m venv venv
source venv/bin/activate

# 3. Install dependencies
pip install -r requirements.txt

# 4. Start Flask backend server
python3 app.py
```

#### Frontend Setup (Node.js 18+)

```bash
cd frontend
npm install
npm run dev
```

---

## 📡 REST API Summary

| Method | Endpoint | Description |
|---|---|---|
| `POST` | `/api/v1/copilot/run` | Execute 14-step master Copilot discovery workflow |
| `POST` | `/api/v1/copilot/assistant` | Query Research Assistant natural language Q&A |
| `POST` | `/api/v1/molecular-intelligence` | Calculate descriptors, QED, and functional groups |
| `POST` | `/api/v1/predict-admet` | Predict ESOL solubility, BBB, Ames, and toxicity |
| `POST` | `/api/v1/predict-affinity` | Predict $pK_d$ binding affinity against target FASTA |
| `POST` | `/api/v1/virtual-screening` | Screen compound against 50-target protein panel |
| `POST` | `/api/v1/docking` | Execute 3D AutoDock Vina molecular docking |
| `POST` | `/api/v1/repurpose` | Run multi-vector drug repurposing analysis |
| `POST` | `/api/v1/optimize-lead` | Perform lead optimization & bioisostere replacement |
| `POST` | `/api/v1/compare` | Compare multiple compounds side-by-side |
| `POST` | `/api/v1/report` | Build publication Markdown scientific report |

---

## 🧪 Quality Verification & Testing

Verify system integrity using the automated quality pipeline:

```bash
# 1. Linting & Formatting
ruff check .
black --check .

# 2. Static Type Checking
mypy .

# 3. Backend Test Suite & Coverage
python3 -m pytest --cov=. --cov-report=term-missing

# 4. Frontend Production Build
cd frontend
npm run build
```

---

## 📁 Repository Structure

```text
Drug-Target-Interaction-Visualizer/
├── ai/                     # Computational chemistry & machine learning engines
├── api/                    # Flask REST API controllers & route definitions
├── copilot/                # AI Copilot master orchestrator, reasoning & recommendation engines
├── deploy/                 # Kubernetes manifests & Nginx production configurations
├── docs/                   # System Architecture, API Specs, MLOps & Copilot documentation
├── frontend/               # React 19 / TypeScript / Tailwind CSS v4 web application
├── ml/                     # MLOps dataset manager, experiment tracker & drift detector
├── models/                 # Serialized Machine Learning model artifacts (.joblib)
├── repository/             # Redis / In-memory hybrid caching repository
├── schemas/                # Dataclass & Pydantic request/response schemas
├── services/               # Service layer orchestrating AI modules & external APIs
├── tests/                  # Unit, integration, MLOps, workspace & Copilot test suite
├── utils/                  # Telemetry, Prometheus metrics, profiler & export tools
└── workspace/              # Research workspace project manager & report builder
```

---

## 📜 Citation

If you use this platform in academic research or software projects, please cite:

```bibtex
@software{dtiv_platform_2026,
  author = {Drug-Target Interaction Visualizer Team},
  title = {Drug-Target Interaction Visualizer: Enterprise AI Computational Drug Discovery Platform},
  year = {2026},
  version = {1.0.0},
  url = {https://github.com/username/Drug-Target-Interaction-Visualizer}
}
```

---

## 📄 License

Distributed under the **MIT License**. See [`LICENSE`](LICENSE) for details.

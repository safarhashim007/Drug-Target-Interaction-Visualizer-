# Research Workspace & Scientific Report Engine (Version 4.4)

## Overview
Version 4.4 transforms the platform from an AI prediction engine into a collaborative research workspace for drug discovery teams.

---

## 1. Workspace Architecture (`workspace/`)

```text
workspace/
├── project_manager.py     # Thread-safe project & compound portfolio manager
├── comparison_engine.py    # Side-by-side descriptor & ADMET comparison engine
└── report_builder.py       # Publication-quality Markdown report generator
```

---

## 2. API Specifications (`/api/v1`)

| Method | Endpoint | Description |
|---|---|---|
| `GET` | `/api/v1/projects` | List all research projects |
| `POST` | `/api/v1/projects` | Create a new research project workspace |
| `GET` | `/api/v1/projects/<id>` | Retrieve project details by ID |
| `POST` | `/api/v1/compare` | Compare multiple SMILES compounds side-by-side |
| `POST` | `/api/v1/report` | Build a publication-grade scientific report |

---

## 3. Verification & Test Metrics
- **Automated Tests**: 273 passing unit and integration tests (`pytest -v`).
- **Code Coverage**: **95%** across all backend modules.

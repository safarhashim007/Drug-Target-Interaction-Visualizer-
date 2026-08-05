# Changelog

All notable changes to the **Drug-Target Interaction Visualizer** platform will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

---

## [1.0.0] - 2026-08-05

### Added
- **AI Drug Discovery Copilot & Research Assistant**: 14-step automated discovery workflow orchestrator (`copilot/orchestrator.py`).
- **Deterministic AI Recommendation & Explanation Engines**: Rule-based priority action alerts and module provenance citations (`copilot/recommendation_engine.py`, `copilot/explanation_engine.py`).
- **Research Assistant Q&A Chat Panel**: Un-hallucinated Q&A interface powered by computational context results (`copilot/reasoning.py`).
- **Research Workspace & Scientific Report Engine**: Multi-molecule comparison solver, project portfolio manager, and publication Markdown report builder (`workspace/`).
- **Enterprise MLOps Infrastructure**: Dataset versioning with SHA256 checksums, experiment tracking, drift detection, and SHAP feature explainability (`ml/`).
- **Production Machine Learning Models**: Trained Random Forest models for ESOL aqueous solubility regression and Blood-Brain Barrier (BBB) permeability classification.
- **Enterprise DevOps Suite**: Production Dockerfiles, Docker Compose stack with Nginx, Prometheus, Grafana, and Kubernetes manifests (`deploy/`).
- **Production React Frontend**: Built using React 19, TypeScript, Vite, TailwindCSS, Zustand, 3Dmol.js, Cytoscape.js, and Recharts.

### Fixed
- Standardized typing across 130 source files to achieve 0 mypy errors.
- Resolved late import cycles in `ai/__init__.py`.
- Corrected TypeScript alias path resolution and build warnings in `frontend/`.

---

## [0.4.0] - 2026-08-01
- Introduced Research Workspace module and side-by-side compound comparison.

## [0.3.0] - 2026-07-28
- Implemented MLOps dataset tracking and model promotion workflow.

## [0.2.0] - 2026-07-26
- Added AutoDock Vina 3D structural molecular docking and pose interaction analyzer.

## [0.1.0] - 2026-07-25
- Initial release of core REST API, RDKit descriptor calculation, and ADMET predictions.

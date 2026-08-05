# Project Overview — Drug-Target Interaction Visualizer

## Mission
The **Drug-Target Interaction Visualizer** platform bridges the gap between raw chemoinformatics algorithms and interactive discovery interfaces. It provides medicinal chemists with an end-to-end computational suite to evaluate small-molecule drug candidates, predict pharmacokinetics, assess receptor binding, explore biological knowledge graphs, and automate lead optimization.

---

## Technical Stack Overview

### Backend & AI Layer
- **Core Language**: Python 3.11 / 3.13
- **Chemoinformatics**: RDKit (ETKDGv3, QED, Murcko Scaffolds, MMPs)
- **Machine Learning**: Scikit-Learn (Random Forest ESOL & BBB), XGBoost, LightGBM
- **3D Molecular Docking**: AutoDock Vina Engine Abstraction & Receptor Preparation
- **Web Framework**: Flask, Gunicorn WSGI, Gevent / Threaded Execution
- **Caching**: Redis with fallback to thread-safe `InMemoryCacheRepository`
- **Telemetry**: OpenTelemetry tracing & Prometheus client metrics (`/metrics`)

### Frontend UI
- **Framework**: React 19, TypeScript 5, Vite
- **Styling**: Vanilla CSS / TailwindCSS v4 dark theme glassmorphism
- **3D Rendering**: 3Dmol.js WebGL protein-ligand structural viewer
- **Graph Visualization**: Cytoscape.js biological network renderer
- **State & Query**: Zustand, TanStack React Query v5, Axios

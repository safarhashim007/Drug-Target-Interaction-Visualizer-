# Project Roadmap
# Drug-Target Interaction Visualizer
## Version 4.0 & Beyond

**Document Version:** 1.0  
**Status:** Active  
**Last Updated:** August 2026

---

## Completed Versions

| Version | Status | Milestone Summary |
|---|---|---|
| **v2.2** | ✅ Completed | Architecture Refactor (create_app, blueprint pattern, service layer, thin controller) |
| **v2.3** | ✅ Completed | Production Hardening (Rate limiting, CORS, Flask security headers, custom exception hierarchy) |
| **v2.4** | ✅ Completed | Performance & Observability (Hybrid Redis/in-memory cache, Prometheus /metrics, OpenTelemetry) |
| **v3.0** | ✅ Completed | Molecular Intelligence (RDKit descriptors, Lipinski/Veber/Ghose, QED, ECFP4 similarity, SMARTS FGs) |
| **v3.1** | ✅ Completed | ADMET Intelligence (ESOL solubility, BBB, HIA, Ames mutagenicity, hERG liability, bioavailability) |
| **v3.2** | ✅ Completed | Drug–Target Binding Affinity Prediction (1172d joint interaction vector, pKd scoring, model loader) |
| **v3.3** | ✅ Completed | Multi-Target Virtual Screening (50-target panel, parallel thread-pool execution, polypharmacology) |
| **v3.4** | ✅ Completed | Molecular Docking & 3D Structural Biology (ETKDGv3 conformer prep, RCSB PDB retrieval, pose analysis) |
| **v3.5** | ✅ Completed | Drug Repurposing & Biomedical Knowledge Graph (Heterogeneous graph backend, multi-vector ranking, provenance) |
| **v3.6** | ✅ Completed | Molecular Dynamics & Binding Stability Analysis (Simulation state machine, trajectory analysis, MM/GBSA) |
| **v3.7** | 🔄 In Progress | Lead Optimization & SAR Intelligence (SARAnalyzer, MMPA, Murcko scaffold, bioisosteres, multi-objective lead opt) |

---

## Planned Future Releases

### Version 4.0 – AI-Powered Computational Drug Discovery Platform (Flagship Release)

**Target Date:** Q4 2026  
**Primary Focus:** Validated ML models, modern web interface, batch processing, research-grade reproducibility.

- [ ] **Validated ML Models Integration (MoleculeNet)**
  - Integrate trained Random Forest model on ESOL for aqueous solubility
  - Integrate trained Random Forest on BBBP for BBB permeability
  - Integrate trained multi-label RF on Tox21 for mutagenicity and toxicity endpoints
  - Update all response schemas to reflect validated model provenance metadata
- [ ] **Modern Single-Page Frontend Architecture (v2 Frontend)**
  - Rebuild frontend with component-based structure (Vue.js or React + Vite)
  - Dedicated ADMET visualization dashboard with risk radar charts
  - Multi-target screening hits table with interactive target filtering
  - Interactive Cytoscape.js Knowledge Graph network viewer
  - Time-series trajectory plots for MD simulation (RMSD, RMSF, Rg, H-bonds)
  - Lead optimization candidate rank table with bioisostere interactive drawer
- [ ] **Batch Analysis & Data Ingestion**
  - CSV / JSON batch upload endpoint for bulk SMILES processing
  - Asynchronous background execution for batch jobs
  - Compressed zip download for multi-compound report bundles
- [ ] **Scientific Documentation & Governance**
  - Complete OpenAPI 3.0 specification export
  - Model card documentation for every integrated predictor

---

### Version 4.5 – Advanced Deep Learning & Generative Chemistry

**Target Date:** Q2 2027  
**Primary Focus:** Graph Neural Networks, transformer embeddings, generative molecule design.

- [ ] **Graph Neural Network (GNN) Affinity Engines**
  - GraphDTA / AttentiveFP ONNX model integration trained on DAVIS & KIBA datasets
  - PyTorch Geometric inference bridge for molecular graph features
- [ ] **Protein Language Models (pLMs)**
  - ESM-2 (8M/35M parameter) ONNX embeddings replacing k-mer composition
- [ ] **Generative Lead Optimization**
  - REINVENT / SMILES-LSTM generative model integration for de novo candidate generation
  - Scaffold-constrained molecular generation
- [ ] **Real Docking Engine Subprocess Integration**
  - AutoDock-GPU / GNINA real docking execution wrapper
  - DiffDock deep learning docking model integration

---

### Version 5.0 – Enterprise Autonomous Discovery Engine

**Target Date:** Q4 2027  
**Primary Focus:** Async job orchestrator, multi-user workspaces, autonomous AI agent integration.

- [ ] **Async Task Queue Architecture (Celery + Redis)**
  - Full async job queue for MD simulations, docking, and screening
  - Job status polling (`GET /jobs/{id}`) and WebSocket progress updates
- [ ] **Multi-User Research Workspaces**
  - User authentication and persistent project management (PostgreSQL)
  - Shared research project workspaces and experiment versioning
- [ ] **Autonomous AI Drug Discovery Agents**
  - LLM-assisted scientific hypothesis generation and automated campaign execution
  - Natural language interface for computational drug discovery workflows

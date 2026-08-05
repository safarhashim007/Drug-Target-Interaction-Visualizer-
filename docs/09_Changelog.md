# Changelog
# Drug-Target Interaction Visualizer

All notable changes to this project will be documented in this file.
The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

---

## [3.7.0] - 2026-08-04

### Added
- **Structure–Activity Relationship (SAR) Engine (`ai/sar.py`)**
  - `SARAnalyzer`: Activity cliff detection, SAR trend correlation, functional group contribution, steric and electronic effect analysis.
- **Matched Molecular Pair Analysis (`ai/matched_pairs.py`)**
  - `MatchedPairAnalyzer`: Single-step transformation catalog, property delta calculations, activity delta estimation.
- **Scaffold Analysis Engine (`ai/scaffold.py`)**
  - `ScaffoldAnalyzer`: Murcko scaffold extraction via RDKit, generic framework generation, privileged scaffold detection.
- **Bioisostere Replacement Engine (`ai/bioisosteres.py`)**
  - `BioisostereEngine`: Replacement suggestions for hydroxyl, amide, ester, carboxyl, halogens, phenyl, heterocycles, sulfonamide with potency/ADMET impact estimates.
- **Physicochemical Optimizer (`ai/physchem_optimizer.py`)**
  - `PhysChemOptimizer`: Rule-based medicinal chemistry recommendations (MW reduction, LogP tuning, hERG liability mitigation, etc.).
- **Multi-Objective Optimization Engine (`ai/optimization.py`)**
  - `MultiObjectiveOptimizer`: Configurable weighted scoring combining affinity, ADMET, stability, drug-likeness, synthetic accessibility, and toxicity.
- **Lead Optimization Orchestrator (`ai/lead_optimization.py`)**
  - `LeadOptimizer`: Full optimization workflow generating ranked candidates with Pareto optimality filtering.
- **Service Layer & API Endpoints**
  - `lead_optimization_service.py` with caching and Prometheus metric telemetry.
  - Endpoints: `POST /api/v1/analyze-sar`, `POST /api/v1/optimize-lead`, `POST /api/v1/suggest-bioisosteres`, `GET /api/v1/scaffold/{compound}`.
  - Schemas: `schemas/sar.py`, `schemas/optimization.py`, `schemas/bioisostere.py`.
- **Prometheus Metrics & Export Extensions**
  - Metrics: `SAR_LATENCY`, `OPTIMIZATION_LATENCY`, `BIOISOSTERE_LATENCY`, `AVERAGE_OPTIMIZATION_SCORE`.
  - Exports: CSV, Markdown SAR reports, Bioisostere CSV, Optimization reports in `utils/export.py`.

---

## [3.6.0] - 2026-08-04

### Added
- **Molecular Dynamics & Binding Stability Engine**
  - `SimulationEngine` abstract interface and state machine (`SimulationJob`).
  - `DeterministicSimulationEngine` for testing/UI validation (`placeholder=True`).
  - `OpenMMSimulationEngine` interface hook for real MD execution.
  - `TrajectoryAnalyzer`: RMSD, RMSF, Radius of Gyration, H-bond persistence, COM distance.
  - `EnergyAnalyzer`: Potential/Kinetic/Total energy time-series, MM/GBSA ΔG estimation.
  - `StabilityScorer`: Composite binding stability scoring and classification.
  - Service layer `simulation_service.py` and endpoint `POST /api/v1/simulate-complex`.

---

## [3.5.0] - 2026-08-04

### Added
- **Biomedical Knowledge Graph & Drug Repurposing**
  - `GraphBackend` interface and `InMemoryGraphBackend` implementation.
  - Entity databases: `DrugDatabase`, `DiseaseDatabase`, `PathwayDatabase`, 50-target panel.
  - `GraphBuilder` and graph traversal algorithms (shortest path, neighborhood, centrality).
  - Multi-vector disease ranking ensemble (`graph_ranking.py`).
  - Drug repurposing engine (`repurposing.py`) and evidence generator (`evidence.py`).
  - Endpoints: `POST /api/v1/repurpose-drug`, `GET /api/v1/drug-network/{drug}`, `GET /api/v1/disease-network/{disease}`, `GET /api/v1/graph-statistics`.

---

## [3.4.0] - 2026-08-04

### Added
- **Molecular Docking & 3D Structural Biology**
  - `DockingEngine` interface and `AutoDockVinaEngine` implementation.
  - 3D ligand preparation via RDKit ETKDGv3 (`ligand_preparation.py`).
  - Receptor preparation and grid box calculation (`protein_preparation.py`).
  - PDB structure downloader and parser (`protein_structure.py`).
  - Pose interaction analyzer (`pose_analysis.py`).
  - Endpoint: `POST /api/v1/dock-molecule`.

---

## [3.3.0] - 2026-08-04

### Added
- **Multi-Target Virtual Screening**
  - Curated 50-target human protein database (`target_database.py`).
  - Parallel thread-pool screening engine (`virtual_screening.py`).
  - Polypharmacology profiling and target family classification.
  - Endpoint: `POST /api/v1/screen-targets`.

---

## [3.2.0] - 2026-08-04

### Added
- **Drug–Target Binding Affinity Prediction**
  - 1172-dimensional joint interaction feature vector (`interaction_features.py`).
  - Dense protein sequence embeddings (`protein_embeddings.py`).
  - Centralized ML model loader (`model_loader.py`) supporting `.joblib`, `.pkl`, `.onnx`.
  - Endpoint: `POST /api/v1/predict-affinity`.

---

## [3.1.0] - 2026-08-04

### Added
- **ADMET Property Prediction**
  - ESOL aqueous solubility calculation.
  - Blood-brain barrier (BBB) permeability heuristic.
  - Human intestinal absorption (HIA) model.
  - Ames mutagenicity SMARTS structural alerts.
  - hERG cardiotoxicity structural liability detection.
  - Composite oral bioavailability estimation.
  - Endpoint: `POST /api/v1/predict-admet`.

---

## [3.0.0] - 2026-08-04

### Added
- **Molecular Intelligence Engine**
  - RDKit physicochemical descriptor calculation (`descriptors.py`).
  - Drug-likeness evaluation: Lipinski Ro5, Veber filter, Ghose filter, QED (`druglikeness.py`).
  - Functional group detection via SMARTS (`functional_groups.py`).
  - Morgan ECFP4 fingerprint similarity search (`similarity.py`).
  - Endpoints: `POST /api/v1/analyze`, `POST /api/v1/molecular-intelligence`, `GET /api/v1/compound`, `GET /api/v1/sdf`.

---

## [2.4.0] - 2026-08-04

### Added
- **Performance & Observability Stack**
  - Hybrid cache repository (`HybridCacheRepository`) with Redis to in-memory fallback.
  - Prometheus metrics registry (`utils/metrics.py`) and GET `/metrics` endpoint.
  - OpenTelemetry distributed tracing integration.
  - Performance profiler (`utils/profiler.py`) and GET `/profile` endpoint.

---

## [2.3.0] - 2026-08-04

### Added
- **Production Hardening**
  - Request rate limiting via Flask-Limiter.
  - CORS security configuration.
  - HTTP security headers (X-Frame-Options, X-Content-Type-Options, CSP).
  - Custom exception hierarchy and global JSON error handling (`utils/exceptions.py`).

---

## [2.2.0] - 2026-08-04

### Added
- **Architecture Refactor**
  - Application factory pattern `create_app()`.
  - Flask Blueprint registration (`api/routes.py`).
  - Service layer abstraction (`services/`).
  - Typed payload validation layer (`api/validation.py`).

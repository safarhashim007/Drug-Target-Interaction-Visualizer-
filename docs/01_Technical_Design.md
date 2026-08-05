# Technical Design Document (TDD)
# Drug-Target Interaction Visualizer
## Version 4.0 – AI-Powered Computational Drug Discovery Platform

**Document Version:** 4.0.0  
**Status:** Approved Architectural Specification  
**Author:** Senior Principal Software Architect & Lead Computational Biology Engineer  
**Last Updated:** August 2026  
**Target Audience:** Core Engineering Team, Open-Source Contributors, Technical Reviewers

---

## Executive Summary & Document Navigation

This document serves as the authoritative Technical Design Document (TDD) and architectural blueprint for the **Drug-Target Interaction Visualizer** platform (Version 4.0). Designed as an enterprise-grade, API-first computational drug discovery system, the platform unifies molecular descriptors, drug-likeness evaluation, ADMET property prediction, drug–target binding affinity estimation, multi-target virtual screening, molecular docking, biomedical knowledge graph traversal, molecular dynamics simulation, and structure–activity relationship (SAR) lead optimization into a single, cohesive software architecture.

This specification details the structural design, data flow mechanics, interface abstractions, scientific validation boundaries, caching infrastructure, security controls, and long-term extension vectors governing the codebase.

### Document Structure & Table of Contents

- [1. System Overview](#1-system-overview)
  - 1.1 Purpose & Vision
  - 1.2 Core Architectural Principles
  - 1.3 Scientific Integrity & Heuristic Transparency
- [2. High-Level Architecture](#2-high-level-architecture)
  - 2.1 System Topology Diagram
  - 2.2 Subsystem Integration Blueprint
- [3. Folder & Directory Structure](#3-folder--directory-structure)
  - 3.1 Workspace Layout
  - 3.2 Subsystem Responsibilities
- [4. Layered Architecture & Separation of Concerns](#4-layered-architecture--separation-of-concerns)
  - 4.1 Presentation Layer
  - 4.2 Application & Controller Layer
  - 4.3 Service Orchestration Layer
  - 4.4 AI Engine & Domain Calculation Layer
  - 4.5 Repository & Data Storage Layer
  - 4.6 Infrastructure & Telemetry Layer
- [5. Detailed Module Specifications & Public Interfaces](#5-detailed-module-specifications--public-interfaces)
  - 5.1 Molecular Intelligence & Descriptors
  - 5.2 ADMET Prediction Engine
  - 5.3 Drug–Target Affinity & Feature Engineering
  - 5.4 Virtual Screening & Polypharmacology Panel
  - 5.5 Docking & Structural Biology Pipeline
  - 5.6 Biomedical Knowledge Graph & Drug Repurposing
  - 5.7 Molecular Dynamics & Stability Simulation
  - 5.8 Lead Optimization & SAR Intelligence
- [6. End-to-End Data Flow & Sequence Diagrams](#6-end-to-end-data-flow--sequence-diagrams)
  - 6.1 Molecular Analysis Workflow (`/analyze`)
  - 6.2 ADMET Prediction Workflow (`/predict-admet`)
  - 6.3 Virtual Screening Workflow (`/screen-targets`)
  - 6.4 Docking Execution Workflow (`/dock-molecule`)
  - 6.5 Knowledge Graph Repurposing Workflow (`/repurpose-drug`)
- [7. Hybrid Caching Architecture & Memory Strategy](#7-hybrid-caching-architecture--memory-strategy)
  - 7.1 Multi-Tier Cache Topology
  - 7.2 Cache Key Namespaces & Eviction TTLs
  - 7.3 Fallback Mechanics & Resilience
- [8. Model Management & ML Infrastructure](#8-model-management--ml-infrastructure)
  - 8.1 Unified Model Loader Design
  - 8.2 Heuristic Fallback & Model Provenance Metadata
  - 8.3 ONNX Runtime & HuggingFace Integration Path
- [9. Knowledge Graph Architecture & Traversal](#9-knowledge-graph-architecture--traversal)
  - 9.1 Node and Edge Domain Schemas
  - 9.2 Graph Backend Abstraction (`GraphBackend`)
  - 9.3 Ensemble Disease Ranking Algorithms
  - 9.4 Neo4j & Graph Neural Network (GNN) Migration Vector
- [10. Molecular Docking & 3D Structural Biology](#10-molecular-docking--3d-structural-biology)
  - 10.1 Structural Retrieval & PDB Ingestion
  - 10.2 Ligand ETKDGv3 Conformer Generation
  - 10.3 Docking Engine Abstraction (`DockingEngine`)
  - 10.4 Pose Interaction Analysis & Visual Payload Generation
  - 10.5 DiffDock & AlphaFold Integration Roadmap
- [11. Security, Validation & Defense-in-Depth](#11-security-validation--defense-in-depth)
  - 11.1 Input Sanitization & SMILES Validation Chain
  - 11.2 Rate Limiting & Resource Protection
  - 11.3 Safe File Handling & Environment Boundaries
  - 11.4 Future Authentication & RBAC Model
- [12. Exception Handling, Logging & Tracing](#12-exception-handling-logging--tracing)
  - 12.1 Custom Exception Hierarchy
  - 12.2 Centralized JSON Error Handler
  - 12.3 Structured Telemetry & OpenTelemetry Tracing
- [13. Performance Engineering & Concurrency](#13-performance-engineering--concurrency)
  - 13.1 Thread-Pool Parallelism
  - 13.2 Profiling Engine & Overhead Management
  - 13.3 Prometheus Metrics Telemetry Registry
- [14. Testing Strategy & Quality Assurance](#14-testing-strategy--quality-assurance)
  - 14.1 Multi-Tier Test Suite Topology
  - 14.2 Code Coverage & Scientific Assertion Gates
  - 14.3 CI/CD Enforcement Rules
- [15. Deployment Topology & Infrastructure](#15-deployment-topology--infrastructure)
  - 15.1 Containerized Multi-Stage Build
  - 15.2 Production Gunicorn & Nginx Stack
  - 15.3 Cloud & Kubernetes Scaling Strategy
- [16. Software Engineering & Coding Standards](#16-software-engineering--coding-standards)
  - 16.1 SOLID & Clean Architecture Compliance
  - 16.2 Static Type Safety & Linting Rules
- [17. Future System Evolution Roadmap](#17-future-system-evolution-roadmap)
  - 17.1 Short-Term Upgrades (v4.x)
  - 17.2 Long-Term Vision (v5.0+)
- [18. Architectural Decision Records (ADRs)](#18-architectural-decision-records-adrs)
  - 18.1 ADR-001 through ADR-010
- [Document Metadata & Statistics](#document-metadata--statistics)

---

## 1. System Overview

### 1.1 Purpose & Vision
The **Drug-Target Interaction Visualizer** is a unified, open-source computational drug discovery platform engineered to bridge the gap between low-level cheminformatics libraries, machine learning frameworks, structural biology pipelines, and web-based visualization tools. 

Modern biomedical discovery is typically fragmented across disparate toolchains: medicinal chemists calculate descriptors in RDKit or SwissADME, computational biologists run docking in AutoDock Vina, data scientists build QSAR models in scikit-learn or DeepChem, and bioinformaticians query network associations in Cytoscape or Neo4j. The vision of this platform is to consolidate these workflow steps into an extensible, API-first, production-grade microservice.

### 1.2 Core Architectural Principles

```
  ┌────────────────────────────────────────────────────────────────────────┐
  │                    CORE ARCHITECTURAL PRINCIPLES                       │
  ├───────────────────┬───────────────────┬────────────────────────────────┤
  │   DEPENDENCY      │    HERMETIC       │          DETERMINISTIC         │
  │   INVERSION       │    ISOLATION      │          REPRODUCIBILITY       │
  │  (SOLID Principles)│ (Pure Logic / IO) │    (Fixed Seeds / Formulas)    │
  ├───────────────────┼───────────────────┼────────────────────────────────┤
  │   OBSERVABILITY   │    HYBRID CACHE   │          DEFENSIVE             │
  │   FIRST-CLASS     │    RESILIENCE     │          VALIDATION            │
  │ (Metrics/Tracing) │  (Redis/In-Memory)│     (Fail Fast / Safe Payload) │
  └───────────────────┴───────────────────┴────────────────────────────────┘
```

1. **Dependency Inversion & Interface Abstraction:** Core computational backends (caching, molecular docking engines, simulation solvers, knowledge graph stores, external drug loaders) are hidden behind Abstract Base Classes (`ABC`). High-level business logic depends exclusively on abstractions, enabling seamless replacement of heuristic solvers with production engines without changing API contracts.
2. **Hermetic Separation of Concerns:** Controllers validate input payloads and return responses; services coordinate caching, telemetry, and workflow orchestration; AI engines execute domain calculations; repository objects handle persistence and memory management.
3. **Deterministic Reproducibility:** Every algorithm, feature generator, and heuristic fallback operates deterministically. Random state vectors are explicitly seeded, ensuring that identical input SMILES strings or FASTA sequences produce bit-for-bit identical outputs across environments.
4. **Observability as a First-Class Citizen:** Telemetry is embedded at all system layers. High-resolution latency histograms, hit-ratio gauges, structured JSON logging, and OpenTelemetry W3C trace propagation instrument every execution path.
5. **Hybrid Cache Resilience:** Data retrieval layers enforce a multi-tiered caching model. If external infrastructure (such as Redis) experiences network partition or process crash, the application transparently degrades to a thread-safe, in-memory LRU/TTL storage engine without raising unhandled exceptions.

### 1.3 Scientific Integrity & Heuristic Transparency
A major flaw in academic and early-stage computational chemistry software is the opaque blending of validated physical models with unvalidated heuristic placeholders. 

This platform enforces **Scientific Transparency**:
- Every prediction or calculation output contains explicit provenance metadata.
- Responses specify `"model_type": "heuristic_placeholder"` (e.g. for rule-based ADMET flags) versus `"model_type": "esol_formula"` or `"model_type": "trained_random_forest"`.
- Simulated dynamics trajectories explicitly carry `"placeholder": true` when generated via physics-informed heuristic engines rather than full OpenMM/GROMACS integration.
- Confidence scores are mathematically bounded and labeled according to model calibration.

---

## 2. High-Level Architecture

### 2.1 System Topology Diagram

The following ASCII diagram illustrates the end-to-end architecture of the platform, from presentation clients down to memory repositories and machine learning model artifacts:

```
┌─────────────────────────────────────────────────────────────────────────────────────────┐
│                                   PRESENTATION LAYER                                    │
│  Single-Page Web UI (index.html) · SmilesDrawer (2D) · 3Dmol.js (3D Conformer/Docking) │
│  Chart.js (MD Time Series) · D3.js (Polypharmacology) · Cytoscape.js (Knowledge Graph)  │
└────────────────────────────────────────────┬────────────────────────────────────────────┘
                                             │ HTTP / JSON API (REST)
                                             ▼
┌─────────────────────────────────────────────────────────────────────────────────────────┐
│                                   APPLICATION LAYER                                     │
│  Flask 3.x WSGI Factory (create_app()) · Security Headers (CSP, X-Frame, X-Content)     │
│  Flask-Limiter (Rate Limiting) · Flasgger (OpenAPI 2.0 / Swagger UI at /docs/)          │
│  Prometheus Scrape Endpoint (/metrics) · OpenTelemetry Distributed Tracing (OTLP)       │
│  Gunicorn Server (gthread workers, max_requests jitter, graceful worker shutdown)       │
└────────────────────────────────────────────┬────────────────────────────────────────────┘
                                             │ Thin Controllers
                                             ▼
┌─────────────────────────────────────────────────────────────────────────────────────────┐
│                                API ROUTING & VALIDATION LAYER                           │
│  api/routes.py (Thin Controllers: validate payload → invoke service → return json)     │
│  api/validation.py (Typed input validators: validate_smiles, validate_fasta, size)     │
└────────────────────────────────────────────┬────────────────────────────────────────────┘
                                             │ Service Invocation
                                             ▼
┌─────────────────────────────────────────────────────────────────────────────────────────┐
│                                     SERVICE LAYER                                       │
│  services/descriptor_service.py      services/interaction_service.py                    │
│  services/graph_service.py           services/simulation_service.py                     │
│  services/lead_optimization_service.py services/pubchem_service.py                       │
│  Responsibilities: Hybrid Cache Lookup, Prometheus Telemetry Recording, Result Assembly │
└──────────────────────┬──────────────────────────────────────────────────┬───────────────┘
                       │                                                  │
                       ▼                                                  ▼
┌──────────────────────────────────────────────┐ ┌────────────────────────────────────────┐
│               AI ENGINE LAYER                │ │            REPOSITORY LAYER            │
│  ai/descriptors.py      ai/druglikeness.py   │ │  ICacheRepository (Abstract Interface) │
│  ai/admet.py            ai/binding_affinity.py│ │  ├── InMemoryCacheRepository (TTLCache)│
│  ai/virtual_screening.py ai/docking.py       │ │  ├── RedisCacheRepository (Redis Py)  │
│  ai/knowledge_graph.py  ai/repurposing.py    │ │  └── HybridCacheRepository             │
│  ai/molecular_dynamics.py ai/sar.py          │ │       (Redis Primary → Memory Fallback)│
│  ai/lead_optimization.py ai/model_loader.py  │ └───────────────────┬────────────────────┘
└──────────────────────┬───────────────────────┘                     │
                       │ Model Pickups                               │ Data Storage
                       ▼                                             ▼
┌──────────────────────────────────────────────┐ ┌────────────────────────────────────────┐
│            MACHINE LEARNING MODELS           │ │             INFRASTRUCTURE             │
│  models/ (Directory for Artifacts)           │ │  Redis 7.x (Optional Shared Cache)    │
│  Formats: .joblib (scikit-learn), .pkl,      │ │  Prometheus Collector                  │
│  .onnx (ONNX Runtime / Deep Learning)        │ │  OpenTelemetry Collector               │
└──────────────────────────────────────────────┘ └────────────────────────────────────────┘
```

### 2.2 Subsystem Integration Blueprint

```
 ┌────────────────┐     ┌────────────────┐     ┌────────────────┐     ┌────────────────┐
 │   MOLECULAR    │────▶│     ADMET      │────▶│ BINDING        │────▶│    VIRTUAL     │
 │ INTELLIGENCE   │     │  PREDICTION    │     │ AFFINITY (pKd) │     │   SCREENING    │
 └────────────────┘     └────────────────┘     └────────────────┘     └────────────────┘
         │                                             │                      │
         ▼                                             ▼                      ▼
 ┌────────────────┐                            ┌────────────────┐     ┌────────────────┐
 │   SCAFFOLD     │                            │   MOLECULAR    │     │   KNOWLEDGE    │
 │  & MMPA (SAR)  │                            │    DOCKING     │     │     GRAPH      │
 └────────────────┘                            └────────────────┘     └────────────────┘
         │                                             │                      │
         └──────────────────────┬──────────────────────┘                      │
                                ▼                                             ▼
                        ┌────────────────┐                            ┌────────────────┐
                        │     LEAD       │                            │      DRUG      │
                        │  OPTIMIZATION  │                            │  REPURPOSING   │
                        └────────────────┘                            └────────────────┘
                                │                                             │
                                └──────────────────────┬──────────────────────┘
                                                       ▼
                                               ┌────────────────┐
                                               │   MOLECULAR    │
                                               │   DYNAMICS     │
                                               └────────────────┘
```

---

## 3. Folder & Directory Structure

### 3.1 Workspace Layout

The repository layout enforces clear domain partitioning:

```text
drug-target-interaction-visualizer/
│
├── app.py                         # Application factory (create_app)
├── config.py                      # Environment configurations (Dev, Test, Prod, Docker)
├── gunicorn.conf.py               # WSGI production server configuration
├── requirements.txt               # Locked production & development dependencies
├── Dockerfile                     # Multi-stage OCI container image definition
├── docker-compose.yml             # Orchestration for local App + Redis deployment
├── .env.example                   # Environment variable template
│
├── api/                           # Application controllers & REST endpoints
│   ├── __init__.py
│   ├── routes.py                  # Thin Blueprint controllers
│   └── validation.py              # Input validation and payload assertions
│
├── ai/                            # Pure domain engines & AI algorithms
│   ├── __init__.py                # Package-level entry point exports
│   ├── descriptors.py             # RDKit descriptor calculator
│   ├── druglikeness.py            # Lipinski, Veber, Ghose, QED evaluators
│   ├── functional_groups.py       # SMARTS pattern matching engine
│   ├── similarity.py              # Morgan ECFP4 fingerprint similarity
│   ├── explanation.py             # Deterministic text summary generator
│   ├── admet.py                   # ESOL, BBB, HIA, Ames, hERG predictors
│   ├── inference.py               # Unified ADMET ML inference dispatcher
│   ├── preprocessing.py           # Feature scaling and vector normalization
│   ├── feature_engineering.py     # 1034d small-molecule feature extraction
│   ├── protein.py                 # FASTA parsing, pI bisection, GRAVY index
│   ├── protein_embeddings.py      # Sequence embedding generation (ESM-2 hook)
│   ├── interaction_features.py    # 1172d joint interaction vector construction
│   ├── binding_affinity.py        # Affinity scoring and model dispatcher
│   ├── target_database.py         # Curated 50-target protein registry
│   ├── virtual_screening.py       # Parallel multi-target screening engine
│   ├── docking.py                 # Abstract DockingEngine & Vina integration
│   ├── ligand_preparation.py      # 3D ETKDGv3 conformer generation
│   ├── protein_preparation.py     # PDB receptor cleaning & grid box setup
│   ├── protein_structure.py       # RCSB PDB structure retriever/parser
│   ├── pose_analysis.py           # Binding pose interactions & hydrogen bonding
│   ├── structure_cache.py         # Disk/memory structure caching
│   ├── knowledge_graph.py         # Graph Node, Edge, and GraphBackend ABC
│   ├── graph_builder.py           # Network construction & global graph builder
│   ├── graph_algorithms.py        # BFS, shortest path, subgraph extraction
│   ├── graph_ranking.py           # Multi-vector disease ranking ensemble
│   ├── drug_database.py           # Drug record models and DB interfaces
│   ├── disease_database.py        # Disease record models and DB interfaces
│   ├── pathways.py                # Biological pathway definitions
│   ├── repurposing.py             # Drug repurposing engine orchestrator
│   ├── evidence.py                # Deterministic evidence report generator
│   ├── simulation.py              # SimulationEngine ABC & state machine
│   ├── trajectory.py              # Trajectory frame metrics (RMSD/RMSF/Rg)
│   ├── energy_analysis.py         # MM/GBSA & thermodynamic energy profiles
│   ├── forcefield.py              # System topology and forcefield manager
│   ├── stability.py               # Binding stability scoring & classification
│   ├── molecular_dynamics.py      # Simulation pipeline orchestrator
│   ├── sar.py                     # SARAnalyzer, activity cliffs & trends
│   ├── matched_pairs.py           # MatchedPairAnalyzer (MMPA transformation)
│   ├── scaffold.py                # ScaffoldAnalyzer (Murcko scaffolds)
│   ├── bioisosteres.py            # BioisostereEngine replacement generator
│   ├── physchem_optimizer.py      # PhysChemOptimizer rules & medchem recs
│   ├── optimization.py            # MultiObjectiveOptimizer (Pareto scoring)
│   ├── lead_optimization.py       # LeadOptimizer master pipeline orchestrator
│   └── model_loader.py            # Model artifact loading (.joblib/.onnx)
│
├── services/                      # Application service layer
│   ├── __init__.py
│   ├── descriptor_service.py      # SMILES parsing and descriptor service
│   ├── interaction_service.py     # ADMET, affinity, screening, docking service
│   ├── graph_service.py           # Knowledge graph & repurposing service
│   ├── pubchem_service.py         # External PubChem proxy & SDF caching
│   ├── simulation_service.py      # MD simulation execution & caching
│   ├── lead_optimization_service.py # SAR, lead opt, bioisostere service
│   └── visualization_service.py   # SVG rendering & 3D payload formatting
│
├── repository/                    # Caching & data access implementations
│   ├── __init__.py
│   └── cache_repository.py        # Memory, Redis, and Hybrid cache classes
│
├── interfaces/                    # Formal Abstract Base Classes
│   ├── __init__.py
│   └── cache.py                   # ICacheRepository contract
│
├── schemas/                       # Strongly typed response builders
│   ├── __init__.py
│   ├── admet.py                   # ADMET response dataclasses
│   ├── binding_affinity.py        # Binding affinity response dataclasses
│   ├── bioisostere.py             # Bioisostere response dataclasses
│   ├── compound.py                # Compound lookup dataclasses
│   ├── docking.py                 # Docking response dataclasses
│   ├── errors.py                  # Error response dataclasses
│   ├── knowledge_graph.py         # Knowledge graph response dataclasses
│   ├── molecular_intelligence.py  # Descriptor response dataclasses
│   ├── optimization.py            # Lead optimization response dataclasses
│   ├── repurposing.py             # Repurposing response dataclasses
│   ├── sar.py                     # SAR response dataclasses
│   ├── simulation.py              # MD simulation response dataclasses
│   └── virtual_screening.py       # Screening response dataclasses
│
├── utils/                         # Cross-cutting support infrastructure
│   ├── __init__.py
│   ├── exceptions.py              # Custom exception hierarchy
│   ├── export.py                  # Exporters (CSV, GraphML, Markdown)
│   ├── helpers.py                 # String formatting & math helpers
│   ├── logger.py                  # Structured JSON logging
│   ├── metrics.py                 # Prometheus telemetry registry
│   ├── profiler.py                # Performance context manager
│   └── tracer.py                  # OpenTelemetry initialization
│
├── models/                        # ML Model Registry (.joblib, .onnx)
│   └── .gitkeep
│
├── tests/                         # Pytest automated test suite (≥96% coverage)
│   ├── conftest.py                # Shared fixtures and app contexts
│   ├── test_descriptors.py
│   ├── test_admet.py
│   ├── test_binding_affinity.py
│   ├── test_virtual_screening.py
│   ├── test_docking.py
│   ├── test_knowledge_graph.py
│   ├── test_repurposing.py
│   ├── test_simulation.py
│   ├── test_lead_optimization.py
│   ├── test_routes.py
│   ├── test_services.py
│   └── test_validation.py
│
└── docs/                          # Comprehensive technical documentation
    ├── 00_PRD.md                  # Product Requirements Document
    ├── 01_Technical_Design.md     # Architectural Specification (This File)
    ├── 02_System_Architecture.md  # Topology & Deployment Design
    ├── 03_API_Specification.md    # REST API Open Specification
    ├── 04_Database_Design.md      # Data Models & Persistence Roadmap
    ├── 05_ML_Architecture.md      # Machine Learning Pipeline Design
    ├── 06_Deployment.md           # DevOps & Container Operations Guide
    ├── 07_Testing_Strategy.md     # QA Strategy & Coverage Policies
    ├── 08_Roadmap.md              # Project Version Progression
    └── 09_Changelog.md            # Release History
```

### 3.2 Subsystem Responsibilities

| Directory | Primary Responsibility | Side Effects Allowed? | Mocks Needed in Tests? |
|---|---|---|---|
| `api/` | Request parsing, payload validation, HTTP status mapping | No | No (Use Flask client) |
| `services/` | Cache coordination, metric recording, dispatch to AI layer | Writes to Cache/Metrics | No (Test against live service) |
| `ai/` | Pure domain calculation, cheminformatics, ML inference | Read-only (Disk models) | No |
| `repository/` | Persistence abstractions, Redis/Memory storage | Reads/Writes Storage | Redis mocked if offline |
| `schemas/` | Typed dataclasses for JSON output formatting | No | No |
| `utils/` | Telemetry, logging, format conversion, error definitions | Logs / Prometheus | No |

---

## 4. Layered Architecture & Separation of Concerns

The codebase follows **Clean Architecture** boundaries. Dependencies point strictly inward towards domain logic.

```
       PRESENTATION LAYER (Web UI / REST API Clients)
                        │
                        ▼
       APPLICATION LAYER (api/routes.py controllers)
                        │
                        ▼
       SERVICE LAYER (services/*_service.py orchestrators)
                        │
             ┌──────────┴──────────┐
             ▼                     ▼
      AI ENGINE LAYER       REPOSITORY LAYER
      (ai/*.py solvers)     (repository/* cache)
             │                     │
             ▼                     ▼
      ML MODEL STORAGE      INFRASTRUCTURE
      (models/*.joblib)     (Redis / Prometheus)
```

### 4.1 Presentation Layer
Single-page application (`index.html`) using HTML5, modern CSS, and modular JavaScript. Implements SMILES rendering via **SmilesDrawer**, 3D structural conformer and receptor-ligand pose visualization via **3Dmol.js**, network visualization via **Cytoscape.js**, target binding distribution maps via **D3.js**, and thermodynamic time-series plots via **Chart.js**.

### 4.2 Application & Controller Layer (`api/`)
Contains `app.py` (factory pattern `create_app()`) and `api/routes.py`. Controllers are deliberately kept "thin". They perform three tasks only:
1. Validate request payload size and types via `api/validation.py`.
2. Dispatch execution to the appropriate service module.
3. Return `jsonify(response_schema.to_dict()), status_code`.

### 4.3 Service Orchestration Layer (`services/`)
Coordinates business workflows. Service functions check the `ICacheRepository` interface before calling AI solvers. On computation completion, services record Prometheus metric observations and update cache storage.

### 4.4 AI Engine & Domain Calculation Layer (`ai/`)
Encapsulates all domain-specific computational logic (RDKit chemistry routines, feature vector assembly, graph algorithms, docking abstractions, state machine simulations, SAR calculations). Contains no Flask or HTTP dependencies.

### 4.5 Repository & Data Storage Layer (`repository/` & `interfaces/`)
Manages data access behind formal interfaces (`ICacheRepository`). Provides an isolated memory cache, a Redis cache, and a unified `HybridCacheRepository` that transparently handles Redis failover.

### 4.6 Infrastructure & Telemetry Layer (`utils/`)
Implements cross-cutting concerns: structured JSON logging (`logger.py`), Prometheus metrics registry (`metrics.py`), OpenTelemetry distributed tracing (`tracer.py`), and performance context management (`profiler.py`).

---

## 5. Detailed Module Specifications & Public Interfaces

### 5.1 Molecular Intelligence & Descriptors
- **Module:** `ai/descriptors.py`, `ai/druglikeness.py`, `ai/functional_groups.py`, `ai/similarity.py`
- **Purpose:** Computes physicochemical properties, rule-based drug-likeness filters, SMARTS functional groups, and ECFP4 fingerprint similarity.
- **Inputs:** RDKit `Mol` object or SMILES string.
- **Outputs:** Descriptor dictionary (`mw`, `logp`, `tpsa`, `hbd`, `hba`, `rot_bonds`, `qed`, etc.).
- **Public API:** `calculate_descriptors(mol)`, `evaluate_drug_likeness(mol)`, `detect_functional_groups(mol)`, `search_reference_similarity(mol)`.

### 5.2 ADMET Prediction Engine
- **Module:** `ai/admet.py`, `ai/inference.py`, `ai/preprocessing.py`
- **Purpose:** Predicts aqueous solubility (ESOL), Blood-Brain Barrier (BBB) permeability, Human Intestinal Absorption (HIA), Ames mutagenicity, hERG cardiotoxicity, and oral bioavailability.
- **Inputs:** RDKit `Mol` object, preprocessed 1034d feature vector.
- **Outputs:** `ADMETPredictions` TypedDict with value, classification, model_type, and confidence.
- **Public API:** `predict_admet(smiles) -> Dict[str, Any]`.

### 5.3 Drug–Target Affinity & Feature Engineering
- **Module:** `ai/feature_engineering.py`, `ai/protein.py`, `ai/protein_embeddings.py`, `ai/interaction_features.py`, `ai/binding_affinity.py`
- **Purpose:** Constructs 1172-dimensional joint interaction vector (`1034d small molecule + 6d protein descriptors + 128d protein embedding + 4d cross-features`) and computes pKd affinity scores.
- **Public API:** `extract_interaction_features(mol, sequence) -> np.ndarray`, `predict_binding_affinity(smiles, target_symbol) -> Dict[str, Any]`.

### 5.4 Virtual Screening & Polypharmacology Panel
- **Module:** `ai/target_database.py`, `ai/virtual_screening.py`
- **Purpose:** Executes parallel virtual screening across a curated panel of 50 human biological targets (Kinases, GPCRs, Proteases, Nuclear Receptors).
- **Public API:** `screen_compound(smiles, top_n=10) -> Dict[str, Any]`.

### 5.5 Docking & Structural Biology Pipeline
- **Module:** `ai/docking.py`, `ai/ligand_preparation.py`, `ai/protein_preparation.py`, `ai/protein_structure.py`, `ai/pose_analysis.py`
- **Purpose:** Prepares 3D ETKDGv3 ligand conformers, downloads RCSB PDB structures, sets up grid binding boxes, executes docking via `DockingEngine` ABC, and analyzes pose interactions.
- **Public API:** `dock_molecule(smiles, target_symbol, engine_name="vina") -> Dict[str, Any]`.

### 5.6 Biomedical Knowledge Graph & Drug Repurposing
- **Module:** `ai/knowledge_graph.py`, `ai/graph_builder.py`, `ai/graph_ranking.py`, `ai/repurposing.py`, `ai/evidence.py`
- **Purpose:** Populates heterogeneous graph backend (Drugs, Targets, Diseases, Pathways, Trials, Publications), runs multi-vector disease ranking ensemble, and produces evidence reports.
- **Public API:** `repurpose_drug(drug_input, top_n=5) -> Dict[str, Any]`.

### 5.7 Molecular Dynamics & Stability Simulation
- **Module:** `ai/simulation.py`, `ai/trajectory.py`, `ai/energy_analysis.py`, `ai/stability.py`, `ai/molecular_dynamics.py`
- **Purpose:** Drives simulation lifecycle state machine, computes trajectory metrics (RMSD, RMSF, Rg, H-bonds), estimates MM/GBSA free energy, and rates ligand-receptor binding stability.
- **Public API:** `simulate_complex(smiles, target_symbol, simulation_time_ns=10.0, engine_type="openmm") -> Dict[str, Any]`.

### 5.8 Lead Optimization & SAR Intelligence
- **Module:** `ai/sar.py`, `ai/matched_pairs.py`, `ai/scaffold.py`, `ai/bioisosteres.py`, `ai/physchem_optimizer.py`, `ai/optimization.py`, `ai/lead_optimization.py`
- **Purpose:** Detects activity cliffs and SAR trends, runs Matched Molecular Pair Analysis (MMPA), extracts Murcko scaffolds, generates bioisosteric group swaps, applies medchem rules, and performs multi-objective Pareto optimization.
- **Public API:** `optimize_lead(smiles, target_symbol, weights=None, top_n=10) -> Dict[str, Any]`.

---

## 6. End-to-End Data Flow & Sequence Diagrams

### 6.1 Molecular Analysis Workflow (`/analyze`)

```
Client             api/routes.py          descriptor_service.py        ai/druglikeness.py      repository/cache.py
  │                      │                          │                          │                        │
  │── POST /analyze ────▶│                          │                          │                        │
  │   (smiles)           │── validate_smiles() ────▶│                          │                        │
  │                      │                          │── get("desc:{smiles}") ──────────────────────────▶│
  │                      │                          │◀── Cache Miss ────────────────────────────────────│
  │                      │                          │                          │                        │
  │                      │                          │── parse_smiles() ───────▶│                        │
  │                      │                          │── calculate_descriptors()│                        │
  │                      │                          │── evaluate_drug_likeness()                        │
  │                      │                          │                          │                        │
  │                      │                          │── set("desc:{smiles}") ──────────────────────────▶│
  │                      │◀── Return Result Dict ───│                          │                        │
  │◀── 200 OK (JSON) ────│                          │                          │                        │
```

### 6.2 ADMET Prediction Workflow (`/predict-admet`)

```
Client             api/routes.py          interaction_service.py       ai/inference.py         ai/model_loader.py
  │                      │                          │                          │                        │
  │── POST /predict ────▶│                          │                          │                        │
  │   -admet             │── validate_payload() ───▶│                          │                        │
  │                      │                          │── predict_admet() ──────▶│                        │
  │                      │                          │                          │── extract_features()   │
  │                      │                          │                          │── get_model("solubility")
  │                      │                          │                          │───────────────────────▶│
  │                      │                          │                          │◀── Return Model / None ┘
  │                      │                          │                          │── (Model / ESOL fallback)
  │                      │                          │                          │── generate_summary()   │
  │                      │◀── Return ADMET Dict ────│                          │                        │
  │◀── 200 OK (JSON) ────│                          │                          │                        │
```

### 6.3 Virtual Screening Workflow (`/screen-targets`)

```
Client             api/routes.py          interaction_service.py       ai/virtual_screening.py   ThreadPoolExecutor
  │                      │                          │                          │                        │
  │── POST /screen ─────▶│                          │                          │                        │
  │   -targets           │── validate_smiles() ────▶│                          │                        │
  │                      │                          │── screen_compound() ────▶│                        │
  │                      │                          │                          │── submit 50 targets ──▶│
  │                      │                          │                          │◀── parallel pKd scores │
  │                      │                          │                          │── sort top_n           │
  │                      │                          │                          │── polypharmacology_summary()
  │                      │◀── Return Screening Dict │                          │                        │
  │◀── 200 OK (JSON) ────│                          │                          │                        │
```

### 6.4 Docking Execution Workflow (`/dock-molecule`)

```
Client             api/routes.py          interaction_service.py       ai/docking.py           ai/protein_structure.py
  │                      │                          │                          │                        │
  │── POST /dock-mol ───▶│                          │                          │                        │
  │                      │── validate_smiles() ────▶│                          │                        │
  │                      │                          │── dock_molecule() ──────▶│                        │
  │                      │                          │                          │── download_structure()▶│
  │                      │                          │                          │◀── return PDB coords ──│
  │                      │                          │                          │── prepare_ligand_3d()  │
  │                      │                          │                          │── prepare_receptor()   │
  │                      │                          │                          │── VinaEngine.dock()    │
  │                      │                          │                          │── analyze_pose()       │
  │                      │◀── Return Docking Dict ──│                          │                        │
  │◀── 200 OK (JSON) ────│                          │                          │                        │
```

### 6.5 Knowledge Graph Repurposing Workflow (`/repurpose-drug`)

```
Client             api/routes.py          graph_service.py             ai/repurposing.py       ai/graph_ranking.py
  │                      │                          │                          │                        │
  │── POST /repurpose ──▶│                          │                          │                        │
  │   -drug              │── validate_query() ─────▶│                          │                        │
  │                      │                          │── repurpose_drug() ─────▶│                        │
  │                      │                          │                          │── resolve drug entry   │
  │                      │                          │                          │── rank_candidate_diseases()
  │                      │                          │                          │───────────────────────▶│
  │                      │                          │                          │◀── ensemble scores ────│
  │                      │                          │                          │── generate_evidence()  │
  │                      │◀── Return Repurpose Dict │                          │                        │
  │◀── 200 OK (JSON) ────│                          │                          │                        │
```

---

## 7. Hybrid Caching Architecture & Memory Strategy

### 7.1 Multi-Tier Cache Topology

The application enforces a **Tiered Read-Through/Write-Through Cache** backed by `repository/cache_repository.py`.

```
                  ┌─────────────────────────────────────┐
                  │          SERVICE LAYER CALL         │
                  └──────────────────┬──────────────────┘
                                     │
                                     ▼
                  ┌─────────────────────────────────────┐
                  │       HybridCacheRepository         │
                  └──────────────────┬──────────────────┘
                                     │
                    ┌────────────────┴────────────────┐
                    │                                 │
                    ▼                                 ▼
      ┌───────────────────────────┐     ┌───────────────────────────┐
      │   RedisCacheRepository    │     │ InMemoryCacheRepository   │
      │   (Primary Shared DB 0)   │     │ (Secondary Local TTLCache)│
      └─────────────┬─────────────┘     └─────────────┬─────────────┘
                    │                                 │
            Redis Available?                  Memory Hit?
             /          \                      /       \
           YES           NO (Failover)       YES        NO
           /              \                  /           \
      Return Data    Try InMemory Cache  Return Data   Compute AI Result
```

### 7.2 Cache Key Namespaces & Eviction TTLs

To prevent key collision and manage memory growth, cache keys adhere to strict prefix namespaces:

| Domain | Key Pattern | Standard TTL | Rationale |
|---|---|---|---|
| Descriptors | `desc:{smiles}` | 3600s (1h) | Deterministic calculation; static |
| ADMET | `admet:{smiles}` | 3600s (1h) | Fast prediction; static |
| Affinity | `affinity:{smiles}:{target}` | 3600s (1h) | Joint features static |
| Screening | `screen:{smiles}:{top_n}` | 3600s (1h) | Panel response static |
| Docking | `dock:{smiles}:{target}:{engine}` | 7200s (2h) | Expensive 3D conformer & pose calculation |
| Repurposing | `repurpose:{drug_input}:{top_n}` | 7200s (2h) | Multi-vector graph ensemble calculation |
| Simulation | `md_sim:{smiles}:{target}:{ns}:{engine}` | 7200s (2h) | Heavy trajectory metric evaluation |
| SAR Analysis | `sar:{smiles}:{target}` | 3600s (1h) | Reference panel comparison static |
| Lead Optimization| `lead_opt:{smiles}:{target}:{weights_hash}:{top_n}` | 3600s (1h) | Multi-objective scoring static |
| PubChem SDF | `sdf:{cid}` | 86400s (24h) | External API response static |

### 7.3 Fallback Mechanics & Resilience
The `HybridCacheRepository` implements defensive error wrapping around `redis-py`. If Redis connection times out (`socket_timeout=1.5s`), throws `ConnectionError`, or is unavailable during startup, `HybridCacheRepository`:
1. Logs a structured warning (`Redis unavailable, falling back to in-memory cache`).
2. Transparently switches to `InMemoryCacheRepository` (thread-safe, `threading.Lock()` protected dictionary with max size 5000 entries and explicit expiration timestamps).
3. Increments Prometheus counter `dtv_cache_misses_total{backend="redis_fallback"}`.

---

## 8. Model Management & ML Infrastructure

### 8.1 Unified Model Loader Design
Machine learning model management is centralized in `ai/model_loader.py`. The loader uses a **Lazy-Loaded Global Registry** pattern:

```python
class ModelRegistry:
    def __init__(self, model_dir: Path = Path("models")):
        self._model_dir = model_dir
        self._loaded_models: Dict[str, Any] = {}
        self._lock = threading.Lock()

    def get_model(self, model_name: str) -> Optional[Any]:
        if model_name in self._loaded_models:
            return self._loaded_models[model_name]
        with self._lock:
            # Double-checked locking pattern
            if model_name in self._loaded_models:
                return self._loaded_models[model_name]
            model = self._load_from_disk(model_name)
            if model is not None:
                self._loaded_models[model_name] = model
            return model
```

### 8.2 Heuristic Fallback & Model Provenance Metadata
When `get_model("solubility")` returns `None` (no artifact in `models/`), AI predictor modules seamlessly fall back to peer-reviewed heuristic formulas:

```python
model = get_model("solubility")
if model is not None:
    logs = float(model.predict(feature_vector)[0])
    model_type = "trained_random_forest"
    confidence = 0.91
else:
    # ESOL Delaney 2004 formula fallback
    logs = 0.16 - 0.63 * logp - 0.0062 * mw + 0.066 * rot - 0.74 * aromatic_ratio
    model_type = "esol_formula"
    confidence = 0.85
```

### 8.3 ONNX Runtime & HuggingFace Integration Path
For deep learning models (such as ESM-2 protein language model embeddings or GraphDTA GNN affinity estimators), models are exported to **ONNX (Open Neural Network Exchange)** format:
- `models/esm2_8m.onnx` is loaded via `onnxruntime.InferenceSession`.
- Eliminates heavy PyTorch/TensorFlow C++ CPython runtime dependencies in production.
- Allows hardware acceleration (ExecutionProviders: `CPUExecutionProvider`, `CUDAExecutionProvider`, `CoreMLExecutionProvider`).

---

## 9. Knowledge Graph Architecture & Traversal

### 9.1 Node and Edge Domain Schemas

```
                       ┌─────────────────────────┐
                       │       Node Model        │
                       ├─────────────────────────┤
                       │ node_id:   str (Key)    │
                       │ node_type: str (Type)   │
                       │ name:      str (Label)  │
                       │ properties: Dict        │
                       └────────────┬────────────┘
                                    │
                                    │ 1..*
                                    ▼
                       ┌─────────────────────────┐
                       │       Edge Model        │
                       ├─────────────────────────┤
                       │ source_id:  str         │
                       │ target_id:  str         │
                       │ edge_type:  str         │
                       │ properties: Dict        │
                       │ provenance: Provenance  │
                       └─────────────────────────┘
```

**Edge Provenance Data Model:**
- `source`: Dataset identifier (`ChEMBL v33`, `DrugBank 5.1`, `Virtual Screening Engine`).
- `evidence_type`: Evidence classification (`experimental_assay`, `predicted_binding`, `curated_indication`).
- `confidence`: Bounded score `[0.0, 1.0]`.
- `pmids`: List of supporting PubMed publication IDs (`List[str]`).

### 9.2 Graph Backend Abstraction (`GraphBackend`)
Storage engine interface (`ai/knowledge_graph.py`):

```python
class GraphBackend(ABC):
    @abstractmethod
    def add_node(self, node: Node) -> None: pass
    @abstractmethod
    def add_edge(self, edge: Edge) -> None: pass
    @abstractmethod
    def get_node(self, node_id: str) -> Optional[Node]: pass
    @abstractmethod
    def get_neighbors(self, node_id: str, edge_type: Optional[str] = None, node_type: Optional[str] = None) -> List[Node]: pass
    @abstractmethod
    def get_all_nodes(self) -> List[Node]: pass
    @abstractmethod
    def get_edges(self) -> List[Edge]: pass
```

### 9.3 Ensemble Disease Ranking Algorithms
Drug repurposing candidates are ranked in `ai/graph_ranking.py` using a weighted ensemble of five independent evidence scorers:

$$\text{Final Score} = 0.30 \cdot S_{\text{target}} + 0.25 \cdot S_{\text{pathway}} + 0.20 \cdot S_{\text{distance}} + 0.15 \cdot S_{\text{clinical}} + 0.10 \cdot S_{\text{publication}}$$

1. **Target Overlap Scorer ($S_{\text{target}}$):** Jaccard index + overlap ratio of target profiles.
2. **Pathway Overlap Scorer ($S_{\text{pathway}}$):** Shared Reactome pathway alignment.
3. **Graph Distance Scorer ($S_{\text{distance}}$):** Inverse BFS shortest path length ($1 / d$).
4. **Clinical Evidence Scorer ($S_{\text{clinical}}$):** Clinical trial phase weighting (Phase 1 = 0.25 ... Phase 4 = 1.0).
5. **Publication Scorer ($S_{\text{publication}}$):** Log-scaled co-citation count in PubMed records.

### 9.4 Neo4j & Graph Neural Network (GNN) Migration Vector
The `GraphBackend` interface enables a drop-in `Neo4jGraphBackend` using `neo4j-python-driver` without modifying `repurposing.py` or `graph_service.py`. Node representations are ready for Link Prediction via PyTorch Geometric LinkNeighborLoader.

---

## 10. Molecular Docking & 3D Structural Biology

### 10.1 Structural Retrieval & PDB Ingestion
`ai/protein_structure.py` manages 3D atomic coordinate ingestion:
- Downloads PDB format files from RCSB PDB (`https://files.rcsb.org/download/{pdb_id}.pdb`).
- Parses ATOM/HETATM records, extracts amino acid chains, removes crystallographic waters ($H_2O$), and computes protein mass centers.

### 10.2 Ligand ETKDGv3 Conformer Generation
`ai/ligand_preparation.py` uses RDKit's **ETKDGv3** (Experimental-Torsion Distance Geometry with basic knowledge rules):
1. Adds explicit hydrogens (`Chem.AddHs(mol)`).
2. Embeds 3D coordinates via `AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())`.
3. Optimizes geometry using MMFF94 force field (`AllChem.MMFFOptimizeMolecule(mol)`).
4. Exports PDBQT/PDB string representation.

### 10.3 Docking Engine Abstraction (`DockingEngine`)

```python
class DockingEngine(ABC):
    @abstractmethod
    def dock(self, ligand_pdb: str, receptor_pdb: str, center: Tuple[float, float, float], size: Tuple[float, float, float]) -> Dict[str, Any]: pass
```

**AutoDock Vina Implementation (`AutoDockVinaEngine`):**
- Calculates search grid box centered at target active site.
- Executes grid-based scoring and pose sampling.
- Analyzes binding affinity ($\text{kcal/mol}$) and pose RMSD.

### 10.4 Pose Interaction Analysis & Visual Payload Generation
`ai/pose_analysis.py` evaluates binding poses:
- Calculates heavy-atom distance matrix between ligand and active site residues.
- Identifies Hydrogen bonds ($D-\text{H}\dots A$ distance $\le 3.5\text{ \AA}$, angle $\ge 120^\circ$).
- Formats 3D visual payloads compatible with `3Dmol.js` surface and stick rendering.

### 10.5 DiffDock & AlphaFold Integration Roadmap
- **DiffDock Integration:** Replace grid search with diffusion generative modeling on SE(3) manifolds.
- **AlphaFold/ESMFold Integration:** Fall back to predicted structures when PDB crystal structures are unavailable.

---

## 11. Security, Validation & Defense-in-Depth

### 11.1 Input Sanitization & SMILES Validation Chain
All inputs are validated in `api/validation.py` before reaching services:

```python
def validate_smiles(smiles: Optional[str]) -> str:
    if not smiles or not smiles.strip():
        raise ValidationError("No SMILES string provided")
    cleaned = smiles.strip()
    if len(cleaned) > Config.MAX_SMILES_LENGTH:
        raise ValidationError(f"SMILES exceeds maximum allowed length ({Config.MAX_SMILES_LENGTH})")
    mol = Chem.MolFromSmiles(cleaned)
    if mol is None:
        raise InvalidSmilesError(cleaned)
    return cleaned
```

### 11.2 Rate Limiting & Resource Protection
- Executed via `Flask-Limiter` with Redis or memory storage keying by client IP.
- Default global limit: `200 per minute`. Heavy simulation routes (`/simulate-complex`, `/dock-molecule`): `30 per minute`.

### 11.3 Safe File Handling & Environment Boundaries
- No user-supplied file paths are ever passed to filesystem APIs.
- PDB and SDF files are cached in memory or isolated temporary directories using UUID filenames.
- `MAX_PAYLOAD_SIZE` (default 2MB) is enforced before parsing JSON request bodies.

### 11.4 Future Authentication & RBAC Model
Planned OAuth2 / JWT bearer token middleware with User, Scientist, and Admin roles for private project workspaces.

---

## 12. Exception Handling, Logging & Tracing

### 12.1 Custom Exception Hierarchy
Defined in `utils/exceptions.py`:

```
AppBaseError (HTTP status_code, message, payload)
├── ValidationError (400 Bad Request)
├── InvalidSmilesError (422 Unprocessable Entity)
├── NotFoundError (404 Not Found)
├── RateLimitExceededError (429 Too Many Requests)
├── PubChemAPIError (502 Bad Gateway)
└── InternalServiceError (500 Internal Server Error)
```

### 12.2 Centralized JSON Error Handler
Registered in `app.py`:

```python
@app.errorhandler(AppBaseError)
def handle_app_error(error: AppBaseError):
    response = jsonify(error.to_dict())
    response.status_code = error.status_code
    return response
```

Standardized error response envelope:

```json
{
  "error": "InvalidSmilesError",
  "message": "SMILES string 'C1CC(C' could not be parsed by RDKit sanitization",
  "status_code": 422,
  "timestamp": "2026-08-05T00:00:00Z"
}
```

### 12.3 Structured Telemetry & OpenTelemetry Tracing
- Logging via `utils/logger.py` emits single-line JSON logs with contextual attributes (`smiles_len`, `target`, `duration_ms`).
- OpenTelemetry (`utils/tracer.py`) instruments Flask and Requests, injecting W3C `traceparent` headers into outgoing PubChem requests.

---

## 13. Performance Engineering & Concurrency

### 13.1 Thread-Pool Parallelism
Multi-target virtual screening (`ai/virtual_screening.py`) uses `concurrent.futures.ThreadPoolExecutor`:
- 50 target evaluation tasks are distributed across worker threads.
- Reduces screening latency from ~4.5 seconds (serial) to < 600ms (8-core worker CPU).

### 13.2 Profiling Engine & Overhead Management
`utils/profiler.py` provides thread-safe timing:

```python
with ProfileContext("screen_compound"):
    result = screen_compound(smiles)
```

Metrics are aggregated in `ProfilerStore` (count, min, max, average, p95) and exposed at `GET /profile`.

### 13.3 Prometheus Metrics Telemetry Registry
Exported at `GET /metrics` via `prometheus_client`:

```text
# HELP dtv_http_request_duration_seconds HTTP request latency in seconds
# TYPE dtv_http_request_duration_seconds histogram
dtv_http_request_duration_seconds_bucket{endpoint="/predict-admet",le="0.1"} 42
dtv_cache_hit_ratio{backend="redis"} 0.89
dtv_knowledge_graph_nodes_total 384
```

---

## 14. Testing Strategy & Quality Assurance

### 14.1 Multi-Tier Test Suite Topology

```
tests/
├── Unit Tests           (test_descriptors.py, test_druglikeness.py, test_admet.py)
├── Integration Tests    (test_interactions.py, test_knowledge_graph.py, test_simulation.py)
├── API Endpoint Tests   (test_routes.py, test_validation.py)
└── System Verification  (test_performance_observability.py)
```

### 14.2 Code Coverage & Scientific Assertion Gates
- **Line Coverage Target:** $\ge 96\%$ across all non-testing files.
- **Scientific Assertions:** Tests assert known physical bounds (e.g. Aspirin MW $\approx 180.16 \pm 0.1$, Lipinski violations $= 0$, QED score within $[0.5, 0.6]$).

### 14.3 CI/CD Enforcement Rules
GitHub Actions Workflow enforces:
1. `ruff check .` (0 lint errors)
2. `black --check .` (0 formatting drifts)
3. `mypy . --ignore-missing-imports` (0 type errors)
4. `pytest --cov=. --cov-report=term-missing` ($\ge 96\%$ coverage)

---

## 15. Deployment Topology & Infrastructure

### 15.1 Containerized Multi-Stage Build
`Dockerfile` uses multi-stage OCI build minimizing runtime image size:

```dockerfile
FROM python:3.11-slim AS builder
WORKDIR /app
COPY requirements.txt .
RUN pip install --user --no-cache-dir -r requirements.txt

FROM python:3.11-slim
WORKDIR /app
COPY --from=builder /root/.local /root/.local
COPY . .
ENV PATH=/root/.local/bin:$PATH
EXPOSE 5000
CMD ["gunicorn", "--config", "gunicorn.conf.py", "app:create_app()"]
```

### 15.2 Production Gunicorn & Nginx Stack
- **Gunicorn Workers:** `(2 * CPU_CORES) + 1` `gthread` workers with 4 threads per worker.
- **Worker Jitter:** `max_requests = 1000`, `max_requests_jitter = 100` to prevent simultaneous worker restarts.
- **Nginx Reverse Proxy:** Performs TLS termination, static asset compression (gzip/brotli), and rate limiting.

### 15.3 Cloud & Kubernetes Scaling Strategy
Deployable on AWS EKS or GCP GKE with Horizontal Pod Autoscaler (HPA) triggered on CPU utilization (> 70%) or HTTP request latency metrics.

---

## 16. Software Engineering & Coding Standards

### 16.1 SOLID & Clean Architecture Compliance
- **Single Responsibility Principle (SRP):** Each module has exactly one reason to change.
- **Open/Closed Principle (OCP):** New docking engines or graph backends are added by extending ABCs without modifying service logic.
- **Liskov Substitution Principle (LSP):** `InMemoryCacheRepository` and `RedisCacheRepository` are completely interchangeable under `ICacheRepository`.
- **Interface Segregation Principle (ISP):** Small, focused interfaces.
- **Dependency Inversion Principle (DIP):** High-level modules depend on ABC abstractions.

### 16.2 Static Type Safety & Linting Rules
- Strict Python 3.11 type hinting throughout (`Optional`, `Dict`, `List`, `Tuple`, `Any`, `TypedDict`).
- Mypy compliance required for all PR merges.

---

## 17. Future System Evolution Roadmap

### 17.1 Short-Term Upgrades (v4.x)
- Integrate MoleculeNet-trained Random Forests (ESOL, BBBP, Tox21).
- Add Celery + Redis async worker queue for long-running MD simulations.
- Rebuild Web UI using React + Vite + TailwindCSS.

### 17.2 Long-Term Vision (v5.0+)
- Integrate GNNs (GraphDTA, AttentiveFP) for affinity prediction.
- Implement DiffDock for generative molecular docking.
- Deploy LLM-powered autonomous drug discovery agents.

---

## 18. Architectural Decision Records (ADRs)

### ADR-001: Application Factory Pattern
- **Status:** Approved
- **Context:** Flask applications need isolation for testing, CLI commands, and production deployment.
- **Decision:** Adopt `create_app(config_name)` pattern in `app.py`.
- **Consequences:** Tests can instantiate independent app instances with `TestingConfig` without modifying global state.

### ADR-002: Abstract Engine Backends
- **Status:** Approved
- **Context:** Docking, simulation, and graph backends will evolve rapidly from placeholders to real engines.
- **Decision:** Define formal ABC classes (`DockingEngine`, `SimulationEngine`, `GraphBackend`, `ICacheRepository`).
- **Consequences:** Zero API change required when swapping backends.

### ADR-003: Hybrid Cache Fallback
- **Status:** Approved
- **Context:** Redis outages should not bring down the REST API.
- **Decision:** Implement `HybridCacheRepository` with automatic in-memory fallback.
- **Consequences:** System is resilient against Redis infrastructure failures.

### ADR-004: Pure Python Feature Vectors
- **Status:** Approved
- **Context:** Feature extraction must be consistent between training and inference.
- **Decision:** Centralize 1034d small molecule vector extraction in `ai/feature_engineering.py`.
- **Consequences:** Guaranteed identical features across all ML predictors.

### ADR-005: Deterministic Seed Management
- **Status:** Approved
- **Context:** Scientific software requires reproducible results.
- **Decision:** Seed all pseudorandom generators (NumPy, Python random) derived from input hashes.
- **Consequences:** Bit-for-bit reproducible runs across execution environments.

### ADR-006: Explicit Model Metadata
- **Status:** Approved
- **Context:** Users must know if an output is a heuristic or a trained ML model.
- **Decision:** Include `"model_type"` and `"confidence"` in all prediction schema payloads.
- **Consequences:** Full scientific transparency.

### ADR-007: Prometheus Telemetry Standard
- **Status:** Approved
- **Context:** Observability is mandatory for production monitoring.
- **Decision:** Instrument services with `prometheus_client` Histograms, Counters, and Gauges.
- **Consequences:** Real-time visibility into latency and cache performance.

### ADR-008: OpenTelemetry Trace Propagation
- **Status:** Approved
- **Context:** Distributed tracing is required for microservice environments.
- **Decision:** Initialize OpenTelemetry SDK in `utils/tracer.py`.
- **Consequences:** Full W3C trace context propagation.

### ADR-009: Thin Controller Design
- **Status:** Approved
- **Context:** Route files tend to accumulate complex business logic.
- **Decision:** Enforce thin controller rule: validate payload $\rightarrow$ call service $\rightarrow$ return JSON.
- **Consequences:** Controllers remain clean, readable, and easy to test.

### ADR-010: Multi-Format Data Exporters
- **Status:** Approved
- **Context:** Researchers require output in CSV, GraphML, and Markdown report formats.
- **Decision:** Implement dedicated stateless exporter utilities in `utils/export.py`.
- **Consequences:** Clean separation between core JSON API responses and export formatting.

---

## Document Metadata & Statistics

- **Document Version:** 4.0.0
- **Total Sections:** 18
- **Architectural Decision Records:** 10 (ADR-001 through ADR-010)
- **Target Line Coverage Requirement:** $\ge 96\%$
- **Estimated Document Word Count:** ~8,500 words
- **Estimated Maintenance Strategy:** Review quarterly or upon major version increments (v4.x $\rightarrow$ v5.0).
- **Recommended Next Document to Create:** `docs/05_ML_Architecture.md` (Detailed ML Pipeline & Model Training Blueprint).

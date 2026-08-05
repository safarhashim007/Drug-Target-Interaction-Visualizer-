# System Architecture Document
# Drug-Target Interaction Visualizer
## Version 4.0 – AI-Powered Computational Drug Discovery Platform

**Document Version:** 4.0.0  
**Status:** Approved Architectural Specification  
**Author:** Principal Software Architect & Infrastructure Lead  
**Last Updated:** August 2026  
**Target Audience:** System Architects, DevOps Engineers, Core Developers, Open-Source Contributors

---

## Executive Summary & Document Navigation

This document defines the complete **System Architecture Specification** for the **Drug-Target Interaction Visualizer** platform (Version 4.0). While the Technical Design Document (`docs/01_Technical_Design.md`) provides low-level module implementation specifics and class-level interfaces, this document establishes the high-level **system topology, infrastructure mechanics, subsystem interactions, deployment architecture, failure domains, and scalability strategies** governing the entire enterprise system.

Designed as an API-first, modular microservice platform for AI-assisted drug discovery, the architecture unifies chemical descriptor processing, ADMET predictions, drug–target binding affinity estimation, virtual screening panels, molecular docking workflows, biomedical knowledge graph traversal, molecular dynamics simulations, and lead optimization (SAR) into a resilient, scalable, and observable system topology.

### Document Navigation & Table of Contents

- [1. Executive Overview](#1-executive-overview)
  - 1.1 Architecture Philosophy & Design Goals
  - 1.2 Scientific Reproducibility & Provenance Guarantees
  - 1.3 Modular AI Platform Vision
- [2. Complete System Architecture](#2-complete-system-architecture)
  - 2.1 Enterprise Topology Blueprint
  - 2.2 System-Wide Boundary Map
- [3. Layered Architecture Specifications](#3-layered-architecture-specifications)
  - 3.1 Presentation & Visualization Layer
  - 3.2 API & Control Plane Layer
  - 3.3 Business Logic & Service Orchestration Layer
  - 3.4 Scientific Engine & Calculation Layer
  - 3.5 Machine Learning & Model Inference Layer
  - 3.6 Knowledge Graph Subsystem
  - 3.7 Data Access & Caching Layer
  - 3.8 Infrastructure & Telemetry Plane
- [4. Component Architecture & Package Boundaries](#4-component-architecture--package-boundaries)
  - 4.1 Core Package Taxonomy
  - 4.2 Dependency Inversion & Component Contracts
- [5. End-to-End Request Lifecycles](#5-end-to-end-request-lifecycles)
  - 5.1 Molecule Analysis Request Pipeline (`/analyze`)
  - 5.2 ADMET Inference Request Pipeline (`/predict-admet`)
  - 5.3 Virtual Screening Request Pipeline (`/screen-targets`)
  - 5.4 Docking Execution Pipeline (`/dock-molecule`)
  - 5.5 Knowledge Graph Repurposing Pipeline (`/repurpose-drug`)
  - 5.6 Lead Optimization Pipeline (`/optimize-lead`)
- [6. AI Subsystem & Computational Pipeline Architecture](#6-ai-subsystem--computational-pipeline-architecture)
  - 6.1 Feature Processing & SMILES Transformation Pipeline
  - 6.2 Docking & Structural Biology Computational Flow
  - 6.3 Machine Learning Model Integration Flow
- [7. Biomedical Knowledge Graph Architecture](#7-biomedical-knowledge-graph-architecture)
  - 7.1 Schema Graph Model
  - 7.2 Ensemble Ranking Mechanics
  - 7.3 Enterprise Persistence Migration Topology
- [8. Deployment & Infrastructure Architecture](#8-deployment--infrastructure-architecture)
  - 8.1 Local & Development Topology
  - 8.2 Containerized Production Stack (Nginx + Gunicorn + Redis)
  - 8.3 Enterprise Cloud & Kubernetes Scaling Blueprint
- [9. Telemetry & Observability Architecture](#9-telemetry--observability-architecture)
  - 9.1 Prometheus Metrics Pipeline
  - 9.2 OpenTelemetry Distributed Tracing
  - 9.3 Structured JSON Log Processing
- [10. Security & Defense-in-Depth Architecture](#10-security--defense-in-depth-architecture)
  - 10.1 Input Sanitization & Payload Boundaries
  - 10.2 Rate Limiting & Resource Protection
  - 10.3 Enterprise Authentication & Authorization Roadmap
- [11. Scalability & Asynchronous Processing Strategy](#11-scalability--asynchronous-processing-strategy)
  - 11.1 Horizontal Scaling & Thread Parallelism
  - 11.2 Distributed Task Queue Architecture (Celery + Redis / RabbitMQ)
- [12. High Availability, Fault Tolerance & Resilience](#12-high-availability-fault-tolerance--resilience)
  - 12.1 Circuit Breaker & Fallback Patterns
  - 12.2 Stateless Application Tier
- [13. System Extension & Plugin Architecture](#13-system-extension--plugin-architecture)
  - 13.1 Plug-and-Play AI Engine Contracts
  - 13.2 Storage & Model Loader Pluggability
- [14. Version Evolution & Incremental Architecture Growth](#14-version-evolution--incremental-architecture-growth)
  - 14.1 Milestone Feature Progression (v1.0 $\rightarrow$ v5.0)
- [15. Future Enterprise & Cloud SaaS Vision](#15-future-enterprise--cloud-saas-vision)
  - 15.1 React UI, Real ML, OpenMM, Neo4j & Cloud Tenant Isolation
- [Architecture Summary & Metadata](#architecture-summary--metadata)

---

## 1. Executive Overview

### 1.1 Architecture Philosophy & Design Goals
The **Drug-Target Interaction Visualizer** platform is engineered to solve a fundamental challenge in computational biology and medicinal chemistry: the extreme fragmentation of drug discovery software. Traditionally, molecular descriptor generation, ADMET filtering, binding affinity scoring, docking, knowledge graph analysis, and dynamics simulations are conducted in isolated, non-interoperable environments.

The platform's architecture is built on five non-negotiable architectural pillars:

```
  ┌─────────────────────────────────────────────────────────────────────────┐
  │                    FIVE ARCHITECTURAL PILLARS                           │
  ├───────────────────┬───────────────────┬─────────────────────────────────┤
  │    STATELESS      │    HERMETIC       │          HYBRID CACHE           │
  │    EXECUTION      │    DECOUPLING     │           RESILIENCE            │
  │  (Horizontal HPA) │  (Domain vs I/O)  │      (Redis → Memory)           │
  ├───────────────────┼───────────────────┼─────────────────────────────────┤
  │   OBSERVABILITY   │     SCIENTIFIC    │                                 │
  │     BY DESIGN     │    TRANSPARENCY   │                                 │
  │(Metrics & Tracing)│ (Provenance Flags)│                                 │
  └───────────────────┴───────────────────┴─────────────────────────────────┘
```

1. **Stateless Execution Tier:** All API controllers and service modules operate statelessly. Request context is passed explicitly in input payloads or retrieved from shared caching infrastructure, enabling horizontal auto-scaling across Kubernetes pods or cloud instances.
2. **Hermetic Decoupling of Scientific Logic:** Domain calculation logic (`ai/`) contains zero HTTP framework dependencies (no Flask, Gunicorn, or Request context references). AI engines accept pure Python primitives, NumPy arrays, or RDKit molecular objects, enabling direct reuse in CLI scripts, batch pipelines, or alternative Web frameworks.
3. **Hybrid Cache Resilience:** High-throughput endpoint caching uses a dual-tiered strategy (`HybridCacheRepository`). The primary shared cache uses Redis; if network partition or service interruption occurs, the system seamlessly fails over to an in-memory, thread-safe TTL cache without raising 500 errors to the client.
4. **Observability by Design:** Prometheus telemetry counters, histograms, and gauges, structured JSON logging, and OpenTelemetry trace propagation are embedded into standard service execution paths.
5. **Scientific Transparency & Provenance:** Every response payload explicitly declares whether an output was calculated using a peer-reviewed physical/formulaic model (`esol_formula`, `kyte_doolittle`), a trained machine learning model (`trained_random_forest`), or a physics-informed heuristic placeholder (`heuristic_placeholder`).

### 1.2 Scientific Reproducibility & Provenance Guarantees
In computational research, non-reproducible outputs destroy utility. The system guarantees reproducibility through:
- **Explicit Random Seeding:** All pseudorandom generators (NumPy, Python `random`) are deterministically seeded using SHA-256 hashes of input SMILES strings or FASTA sequences.
- **Model Provenance Metadata:** Prediction responses return explicit metadata tags denoting model version, model type, feature dimensions, and calibrated confidence intervals.
- **Stateless Calculation Immutability:** Given identical inputs and model artifacts, the platform produces bit-for-bit identical outputs across environments.

### 1.3 Modular AI Platform Vision
The system is constructed as a pluggable AI platform. Standardized Abstract Base Classes (`ABC`) govern key domain interfaces—such as `DockingEngine`, `SimulationEngine`, `GraphBackend`, and `ICacheRepository`. This design permits early-stage deployment using heuristic solvers while establishing ready-to-use hooks for high-performance backends (e.g., AutoDock Vina $\rightarrow$ DiffDock, In-Memory Graph $\rightarrow$ Neo4j, Random Projections $\rightarrow$ ESM-2 Transformer Embeddings).

---

## 2. Complete System Architecture

### 2.1 Enterprise Topology Blueprint

The following master ASCII diagram illustrates the end-to-end system topology across all tiers, including client interfaces, control planes, computational engines, caching, model storage, observability, and deployment pipelines:

```
┌────────────────────────────────────────────────────────────────────────────────────────────────────────┐
│                                           PRESENTATION TIER                                            │
│                                                                                                        │
│   Web Browser Client (Single-Page Web App: index.html)                                                 │
│   ├── 2D Molecular Structure Rendering (SmilesDrawer)                                                  │
│   ├── 3D Conformer & Receptor-Ligand Docking Pose Viewer (3Dmol.js)                                    │
│   ├── Multi-Target Polypharmacology Distribution Map (D3.js)                                           │
│   ├── Thermodynamic & Trajectory Metrics Time Series (Chart.js)                                        │
│   └── Biomedical Knowledge Graph Network Viewer (Cytoscape.js)                                         │
└───────────────────────────────────────────────────┬────────────────────────────────────────────────────┘
                                                    │
                                                    │ HTTPS / REST API (JSON / CSV / GraphML / Reports)
                                                    ▼
┌────────────────────────────────────────────────────────────────────────────────────────────────────────┐
│                                            APPLICATION TIER                                            │
│                                                                                                        │
│   Nginx Reverse Proxy & Edge Gateway                                                                   │
│   ├── TLS Termination & HTTP/2 Ingress                                                                 │
│   ├── Static Asset Serving & Response Compression (gzip/brotli)                                        │
│   └── Edge Rate Limiting & Client IP Whitelisting                                                      │
│                                                   │
│                                                   ▼
│   Gunicorn WSGI Application Server (gthread workers, 4 threads/worker)                                 │
│   ├── Application Factory (app.py: create_app())                                                       │
│   ├── Flask 3.x Control Plane & Blueprint Routing                                                      │
│   ├── Security Middleware (CSP, X-Frame-Options, X-Content-Type-Options)                               │
│   ├── Rate Limiting Middleware (Flask-Limiter)                                                         │
│   ├── Swagger UI / OpenAPI 2.0 Interactive Documentation (/docs/)                                      │
│   ├── Prometheus Metrics Telemetry Scrape Handler (/metrics)                                           │
│   └── OpenTelemetry Distributed Tracing Middleware (W3C Trace Parent Injection)                        │
└───────────────────────────────────────────────────┬────────────────────────────────────────────────────┘
                                                    │
                                                    │ Internal Function Calls (Thin Controllers)
                                                    ▼
┌────────────────────────────────────────────────────────────────────────────────────────────────────────┐
│                                       API & VALIDATION TIER                                            │
│                                                                                                        │
│   api/routes.py (Thin Route Controllers: validate payload ──▶ call service ──▶ return JSON envelope)   │
│   api/validation.py (Typed Input Assertions: validate_smiles, validate_fasta, validate_payload_size)   │
└───────────────────────────────────────────────────┬────────────────────────────────────────────────────┘
                                                    │
                                                    │ Service Orchestration
                                                    ▼
┌────────────────────────────────────────────────────────────────────────────────────────────────────────┐
│                                          SERVICE LAYER                                                 │
│                                                                                                        │
│   services/descriptor_service.py         services/interaction_service.py                               │
│   services/graph_service.py              services/simulation_service.py                                │
│   services/lead_optimization_service.py    services/pubchem_service.py                                   │
│   services/visualization_service.py                                                                   │
│                                                                                                        │
│   Responsibilities:                                                                                    │
│   1. Multi-Tier Cache Check (ICacheRepository)                                                         │
│   2. Prometheus Telemetry Recording (utils/metrics.py)                                                 │
│   3. Dispatch to Domain Calculators (ai/*)                                                             │
│   4. Schema Packaging & Serialization                                                                  │
└───────────────────────┬────────────────────────────────────────────────────────┬───────────────────────┘
                        │                                                        │
                        ▼                                                        ▼
┌───────────────────────────────────────────────────────┐ ┌──────────────────────────────────────────────┐
│                    AI ENGINE TIER                     │ │               REPOSITORY TIER                │
│                                                       │ │                                              │
│   Molecular Intelligence:                             │ │   ICacheRepository (Interface ABC)           │
│   ├── ai/descriptors.py      ai/druglikeness.py      │ │   ├── InMemoryCacheRepository (TTLCache)     │
│   ├── ai/functional_groups.py ai/similarity.py        │ │   ├── RedisCacheRepository (Redis Py)        │
│   └── ai/explanation.py                              │ │   └── HybridCacheRepository                  │
│                                                       │ │        (Redis Primary ──▶ Memory Fallback)   │
│   ADMET & Affinity Prediction:                        │ └──────────────────────┬───────────────────────┘
│   ├── ai/admet.py            ai/inference.py          │                        │
│   ├── ai/feature_engineering.py                       │                        ▼
│   ├── ai/protein.py          ai/protein_embeddings.py│ ┌──────────────────────────────────────────────┐
│   └── ai/binding_affinity.py ai/interaction_features.py│ │            PERSISTENCE & MODEL TIER          │
│                                                       │ │                                              │
│   Virtual Screening & Docking:                        │ │   Redis 7.x Cluster                          │
│   ├── ai/target_database.py  ai/virtual_screening.py│ │   └── Shared Key-Value Caching (DB 0)        │
│   ├── ai/docking.py          ai/ligand_preparation.py│ │                                              │
│   ├── ai/protein_prep.py     ai/protein_structure.py │ │   Machine Learning Model Registry (models/)  │
│   └── ai/pose_analysis.py    ai/structure_cache.py   │ │   ├── scikit-learn Models (.joblib)          │
│                                                       │ │   ├── Pickle Models (.pkl)                   │
│   Knowledge Graph & Repurposing:                      │ │   └── ONNX Deep Learning Models (.onnx)      │
│   ├── ai/knowledge_graph.py  ai/graph_builder.py      │ └──────────────────────────────────────────────┘
│   ├── ai/graph_algorithms.py ai/graph_ranking.py      │
│   ├── ai/drug_database.py    ai/disease_database.py   │ ┌──────────────────────────────────────────────┐
│   ├── ai/pathways.py         ai/repurposing.py        │ │             OBSERVABILITY TIER               │
│   └── ai/evidence.py                                  │ │                                              │
│                                                       │ │   Prometheus Metrics Collector               │
│   Simulation & Dynamics:                              │ │   └── Scrapes GET /metrics                   │
│   ├── ai/simulation.py       ai/trajectory.py         │ │                                              │
│   ├── ai/energy_analysis.py  ai/stability.py          │ │   OpenTelemetry Collector                    │
│   ├── ai/forcefield.py       ai/molecular_dynamics.py│ │   └── Receives OTLP W3C Spans                │
│                                                       │ │                                              │
│   Lead Optimization & SAR:                            │ │   Structured JSON Logs                       │
│   ├── ai/sar.py              ai/matched_pairs.py     │ │   └── Log Aggregator (Loki/ELK/CloudWatch)   │
│   ├── ai/scaffold.py         ai/bioisosteres.py       │ └──────────────────────────────────────────────┘
│   ├── ai/physchem_optimizer.py ai/optimization.py     │
│   ├── ai/lead_optimization.py                         │
│   └── ai/model_loader.py                              │
└───────────────────────────────────────────────────────┘
```

### 2.2 System-Wide Boundary Map

```
                  ┌──────────────────────────────────┐
                  │          EXTERNAL USERS          │
                  │   (Web Browsers / API Scripts)   │
                  └────────────────┬─────────────────┘
                                   │ HTTPS
                                   ▼
                  ┌──────────────────────────────────┐
                  │      SECURITY & RATE LIMITING    │
                  │   (Flask-Limiter / CORS / CSP)   │
                  └────────────────┬─────────────────┘
                                   │ Trusted Request
                                   ▼
┌─────────────────────────────────────────────────────────────────────┐
│                          APPLICATION BOUNDARY                       │
│                                                                     │
│  api/routes.py ──▶ services/*_service.py ──▶ ai/*.py               │
│                                                                     │
└────────┬─────────────────────────┬──────────────────────────┬───────┘
         │ Internal                │ Model Read               │ Query
         ▼                         ▼                          ▼
┌─────────────────┐       ┌──────────────────┐       ┌──────────────────┐
│ HYBRID CACHE    │       │ ML MODEL STORE   │       │ EXTERNAL APIS    │
│ (Redis / Memory)│       │ (models/*.onnx)  │       │ (PubChem / PDB)  │
└─────────────────┘       └──────────────────┘       └──────────────────┘
```

---

## 3. Layered Architecture Specifications

The system is strictly partitioned into eight architectural layers:

```
  Layer 1: PRESENTATION LAYER          (Web UI / Interactive Visualizations)
  Layer 2: API & CONTROL PLANE LAYER   (Flask Routes / OpenAPI / Validation)
  Layer 3: SERVICE LAYER               (Workflow Orchestration / Cache / Metrics)
  Layer 4: AI DOMAIN LAYER             (Pure Chemistry Algorithms & Solvers)
  Layer 5: MACHINE LEARNING LAYER      (Model Registry / ONNX Runtime)
  Layer 6: KNOWLEDGE GRAPH SUBSYSTEM   (Heterogeneous Biomedical Graph)
  Layer 7: DATA ACCESS & CACHING LAYER (Hybrid Redis / Memory Repository)
  Layer 8: INFRASTRUCTURE PLANE        (Gunicorn / Docker / Telemetry)
```

### 3.1 Presentation & Visualization Layer
- **Components:** `index.html`, SmilesDrawer, 3Dmol.js, Chart.js, D3.js, Cytoscape.js.
- **Role:** Renders interactive chemical structures, 3D receptor-ligand poses, thermodynamic time-series plots, polypharmacology radar charts, and knowledge graph networks directly in client browsers.
- **Boundary:** Communicates with the backend exclusively via asynchronous HTTP REST requests.

### 3.2 API & Control Plane Layer
- **Components:** `app.py`, `api/routes.py`, `api/validation.py`.
- **Role:** Handles WSGI app initialization, Blueprint registration, request payload size validation, SMILES/FASTA sanitization, rate limiting, and HTTP status code serialization.
- **Boundary:** Implements the **Thin Controller Pattern**. Controllers contain zero business logic and delegate execution immediately to the service layer.

### 3.3 Business Logic & Service Orchestration Layer
- **Components:** `services/descriptor_service.py`, `services/interaction_service.py`, `services/graph_service.py`, `services/simulation_service.py`, `services/lead_optimization_service.py`, `services/pubchem_service.py`.
- **Role:** Coordinates cache lookups, records Prometheus latency histograms and counter metrics, invokes domain solvers, and packages data into strongly typed schema dataclasses (`schemas/`).

### 3.4 Scientific Engine & Calculation Layer
- **Components:** `ai/descriptors.py`, `ai/druglikeness.py`, `ai/admet.py`, `ai/protein.py`, `ai/virtual_screening.py`, `ai/docking.py`, `ai/molecular_dynamics.py`, `ai/sar.py`, `ai/lead_optimization.py`.
- **Role:** Executes physical, formulaic, and structural chemistry calculations using RDKit, NumPy, and domain algorithms.
- **Boundary:** Completely decoupled from Web frameworks. Functions accept pure Python/RDKit objects and return standard dictionaries or dataclasses.

### 3.5 Machine Learning & Model Inference Layer
- **Components:** `ai/model_loader.py`, `ai/inference.py`, `ai/feature_engineering.py`, `models/`.
- **Role:** Manages small molecule feature extraction (1034-dimensional vectors), protein feature generation (134-dimensional vectors), thread-safe model artifact loading (`.joblib`, `.pkl`, `.onnx`), and ONNX Runtime inference execution.

### 3.6 Knowledge Graph Subsystem
- **Components:** `ai/knowledge_graph.py`, `ai/graph_builder.py`, `ai/graph_ranking.py`, `ai/repurposing.py`, `ai/evidence.py`.
- **Role:** Maintains a heterogeneous biomedical network linking Drugs, Targets, Diseases, Pathways, Clinical Trials, and Publications. Runs a multi-vector disease ranking ensemble algorithm and generates scientific evidence reports.

### 3.7 Data Access & Caching Layer
- **Components:** `interfaces/cache.py`, `repository/cache_repository.py`.
- **Role:** Implements the Repository Pattern for key-value caching (`ICacheRepository`). Features `InMemoryCacheRepository` (local TTLCache), `RedisCacheRepository` (remote Redis database), and `HybridCacheRepository` (primary Redis with automatic in-memory failover).

### 3.8 Infrastructure & Telemetry Plane
- **Components:** `gunicorn.conf.py`, `Dockerfile`, `docker-compose.yml`, `utils/logger.py`, `utils/metrics.py`, `utils/tracer.py`, `utils/profiler.py`.
- **Role:** Governs WSGI process execution, multi-stage OCI containerization, Prometheus metric exposition (`GET /metrics`), OpenTelemetry trace propagation, structured JSON logging, and in-memory execution profiling (`GET /profile`).

---

## 4. Component Architecture & Package Boundaries

### 4.1 Core Package Taxonomy

```
┌────────────────────────────────────────────────────────────────────────────────────────┐
│                                   PACKAGE BOUNDARIES                                   │
├─────────────────┬──────────────────────────────────┬───────────────────────────────────┤
│ Package Name    │ Internal Modules                 │ Primary Responsibility            │
├─────────────────┼──────────────────────────────────┼───────────────────────────────────┤
│ api             │ routes.py, validation.py         │ HTTP Routing, Validation, Status  │
│ services        │ *_service.py                     │ Cache, Metrics, Dispatch          │
│ ai              │ descriptors.py, admet.py, ...    │ Domain Calculation & AI Logic     │
│ repository      │ cache_repository.py              │ Multi-Tier Data Caching           │
│ interfaces      │ cache.py                         │ Abstract Base Class Contracts     │
│ schemas         │ *.py                             │ Response Payload Serialization    │
│ utils           │ logger.py, metrics.py, export.py │ Telemetry, Logging, Formatting    │
│ models          │ *.joblib, *.onnx                 │ ML Model Artifact Storage         │
└─────────────────┴──────────────────────────────────┴───────────────────────────────────┘
```

### 4.2 Dependency Inversion & Component Contracts

High-level services depend exclusively on abstractions (`interfaces/cache.py`), allowing underlying implementations (`repository/cache_repository.py`) to be swapped or upgraded without modifying service code:

```
┌────────────────────────────────────────┐
│   services/lead_optimization_service   │
└───────────────────┬────────────────────┘
                    │ Depends On
                    ▼
┌────────────────────────────────────────┐
│     interfaces/cache.py (ABC)          │
└───────────────────▲────────────────────┘
                    │ Implements
        ┌───────────┴───────────┐
        │                       │
┌───────┴──────────────┐ ┌──────┴───────────────┐
│ InMemoryCacheRepo    │ │ RedisCacheRepository  │
└──────────────────────┘ └───────────────────────┘
```

---

## 5. End-to-End Request Lifecycles

### 5.1 Molecule Analysis Request Pipeline (`/analyze`)

```
Client                  api/routes.py            descriptor_service.py       ai/druglikeness.py      repository/cache.py
  │                          │                            │                          │                        │
  │── POST /analyze ────────▶│                            │                          │                        │
  │   {"smiles": "..."}      │── validate_smiles() ──────▶│                          │                        │
  │                          │                            │── get("desc:{smiles}") ──────────────────────────▶│
  │                          │                            │◀── Cache Miss ────────────────────────────────────│
  │                          │                            │                          │                        │
  │                          │                            │── parse_smiles() ───────▶│                        │
  │                          │                            │── calculate_descriptors()│                        │
  │                          │                            │── evaluate_drug_likeness()                        │
  │                          │                            │                          │                        │
  │                          │                            │── set("desc:{smiles}") ──────────────────────────▶│
  │                          │◀── Return Response Dict ───│                          │                        │
  │◀── 200 OK (JSON) ────────│                            │                          │                        │
```

### 5.2 ADMET Inference Request Pipeline (`/predict-admet`)

```
Client                  api/routes.py            interaction_service.py      ai/inference.py         ai/model_loader.py
  │                          │                            │                          │                        │
  │── POST /predict-admet ──▶│                            │                          │                        │
  │   {"smiles": "..."}      │── validate_payload() ─────▶│                          │                        │
  │                          │                            │── predict_admet() ──────▶│                        │
  │                          │                            │                          │── extract_features()   │
  │                          │                            │                          │── get_model("solubility")
  │                          │                            │                          │───────────────────────▶│
  │                          │                            │                          │◀── Model / None ───────│
  │                          │                            │                          │── (Execute ML / ESOL)  │
  │                          │                            │                          │── generate_summary()   │
  │                          │◀── Return ADMET Payload ───│                          │                        │
  │◀── 200 OK (JSON) ────────│                            │                          │                        │
```

### 5.3 Virtual Screening Request Pipeline (`/screen-targets`)

```
Client                  api/routes.py            interaction_service.py      ai/virtual_screening.py ThreadPoolExecutor
  │                          │                            │                          │                        │
  │── POST /screen-targets ─▶│                            │                          │                        │
  │                          │── validate_smiles() ──────▶│                          │                        │
  │                          │                            │── screen_compound() ────▶│                        │
  │                          │                            │                          │── dispatch 50 tasks ──▶│
  │                          │                            │                          │◀── parallel pKd scores ┘
  │                          │                            │                          │── rank top_n           │
  │                          │                            │                          │── polypharm_summary()  │
  │                          │◀── Return Screening Dict ──│                          │                        │
  │◀── 200 OK (JSON) ────────│                            │                          │                        │
```

### 5.4 Docking Execution Pipeline (`/dock-molecule`)

```
Client                  api/routes.py            interaction_service.py      ai/docking.py           ai/protein_structure.py
  │                          │                            │                          │                        │
  │── POST /dock-molecule ──▶│                            │                          │                        │
  │                          │── validate_smiles() ──────▶│                          │                        │
  │                          │                            │── dock_molecule() ──────▶│                        │
  │                          │                            │                          │── download_structure()▶│
  │                          │                            │                          │◀── return PDB text ────│
  │                          │                            │                          │── prepare_ligand_3d()  │
  │                          │                            │                          │── prepare_receptor()   │
  │                          │                            │                          │── VinaEngine.dock()    │
  │                          │                            │                          │── analyze_pose()       │
  │                          │◀── Return Docking Payload ─│                          │                        │
  │◀── 200 OK (JSON) ────────│                            │                          │                        │
```

### 5.5 Knowledge Graph Repurposing Pipeline (`/repurpose-drug`)

```
Client                  api/routes.py            graph_service.py            ai/repurposing.py       ai/graph_ranking.py
  │                          │                            │                          │                        │
  │── POST /repurpose-drug ─▶│                            │                          │                        │
  │                          │── validate_search_query() ─▶│                          │                        │
  │                          │                            │── repurpose_drug() ─────▶│                        │
  │                          │                            │                          │── resolve drug entry   │
  │                          │                            │                          │── rank_diseases() ────▶│
  │                          │                            │                          │◀── ensemble scores ────│
  │                          │                            │                          │── generate_evidence()  │
  │                          │◀── Return Repurpose Dict ──│                          │                        │
  │◀── 200 OK (JSON) ────────│                            │                          │                        │
```

### 5.6 Lead Optimization Pipeline (`/optimize-lead`)

```
Client                  api/routes.py            lead_opt_service.py         ai/lead_optimization.py ai/matched_pairs.py
  │                          │                            │                          │                        │
  │── POST /optimize-lead ──▶│                            │                          │                        │
  │                          │── validate_smiles() ──────▶│                          │                        │
  │                          │                            │── run_lead_opt() ───────▶│                        │
  │                          │                            │                          │── score baseline       │
  │                          │                            │                          │── analyze_pairs() ────▶│
  │                          │                            │                          │◀── MMP candidates ─────│
  │                          │                            │                          │── Pareto optimizer     │
  │                          │                            │                          │── analyze_sar()        │
  │                          │                            │                          │── generate_medchem()   │
  │                          │◀── Return Lead Opt Dict ───│                          │                        │
  │◀── 200 OK (JSON) ────────│                            │                          │                        │
```

---

## 6. AI Subsystem & Computational Pipeline Architecture

### 6.1 Feature Processing & SMILES Transformation Pipeline

Small molecule input strings undergo structured transformation prior to machine learning inference:

```
SMILES Input ("CC(=O)OC1=CC=CC=C1C(=O)O")
  │
  ▼
RDKit Mol Parser (Chem.MolFromSmiles) ──▶ [Sanitization & Stereochemistry Check]
  │
  ├──────────────────────────────────────────┬──────────────────────────────────────────┐
  ▼                                          ▼                                          ▼
RDKit Descriptors (10d)            Morgan Fingerprint (1024d)                 Protein Descriptors (134d)
[MW, LogP, TPSA, HBD, HBA, ...]    [ECFP4, radius=2, nBits=1024]              [Length, MW, pI, GRAVY, ESM-2 128d]
  │                                          │                                          │
  └──────────────────────────────────────────┼──────────────────────────────────────────┘
                                             ▼
                        Joint Interaction Feature Vector (1172d)
                                             │
                                             ▼
                        Feature Preprocessing (ai/preprocessing.py)
                        [StandardScaler / MinMaxScaler Normalization]
                                             │
                                             ▼
                        Unified ADMET & Affinity Inference Engine (ai/inference.py)
```

### 6.2 Docking & Structural Biology Computational Flow

```
Inputs: SMILES String + Target Protein Symbol (e.g. EGFR)
  │
  ├──▶ Target Lookup (ai/target_database.py) ──▶ Extract PDB ID & Active Site Coordinates
  │
  ├──▶ Structure Retrieval (ai/protein_structure.py) ──▶ Download RCSB PDB File
  │      └── PDB Cleaning: Remove H2O, parse ATOM records, isolate chain
  │
  ├──▶ Ligand 3D Conformer Prep (ai/ligand_preparation.py)
  │      └── Add explicit H's ──▶ ETKDGv3 embedding ──▶ MMFF94 forcefield minimization
  │
  ├──▶ Receptor Prep (ai/protein_preparation.py)
  │      └── Define binding grid box (Center X, Y, Z + Size X, Y, Z)
  │
  ├──▶ Execution via DockingEngine ABC (AutoDockVinaEngine / GNINA)
  │      └── Grid-based search & pose sampling
  │
  └──▶ Pose Analysis (ai/pose_analysis.py)
         └── Heavy atom contact matrix ──▶ Hydrogen bond detection ──▶ 3Dmol.js Payload
```

### 6.3 Machine Learning Model Integration Flow

```
ai/inference.py / ai/binding_affinity.py
  │
  ▼
model_loader.get_model("solubility") (ai/model_loader.py)
  │
  ├── Checks Thread-Safe In-Memory Cache (_loaded_models)
  │     ├── HIT ──▶ Return cached model instance
  │     └── MISS ──▶ Scan models/ directory for (.joblib, .pkl, .onnx)
  │
  ├── Artifact Found?
  │     ├── YES ──▶ Load via joblib/pickle/onnxruntime ──▶ Cache & Return Model
  │     └── NO  ──▶ Return None
  │
  ▼
Execution Branch:
  ├── If Model Exists ──▶ Execute ML Inference (predict_proba / ONNX session.run)
  │                       Set model_type = "trained_random_forest" / "onnx_deepchem"
  │
  └── If Model None   ──▶ Fall back to peer-reviewed formula (ESOL, Kyte-Doolittle)
                          Set model_type = "esol_formula" / "heuristic_placeholder"
```

---

## 7. Biomedical Knowledge Graph Architecture

### 7.1 Schema Graph Model

The knowledge graph subsystem (`ai/knowledge_graph.py`) models heterogeneous biomedical networks:

```
  ┌──────────────┐                  ┌──────────────┐
  │     Drug     │─── Drug->Target ─▶│    Target    │
  └──────┬───────┘                  └──────┬───────┘
         │                                 │
   Drug->Disease                    Target->Disease
         │                                 │
         ▼                                 ▼
  ┌──────────────┐                  ┌──────────────┐
  │   Disease    │◀─ Disease->Path ─│   Pathway    │
  └──────────────┘                  └──────────────┘
         ▲                                 ▲
         │                                 │
  Drug->Clinical                    Target->Pathway
         │
  ┌──────────────┐
  │ClinicalTrial │
  └──────────────┘
```

### 7.2 Ensemble Ranking Mechanics
Candidate diseases for drug repurposing are scored in `ai/graph_ranking.py` using a weighted ensemble:

$$S_{\text{repurpose}} = 0.30 \cdot S_{\text{target}} + 0.25 \cdot S_{\text{pathway}} + 0.20 \cdot S_{\text{distance}} + 0.15 \cdot S_{\text{clinical}} + 0.10 \cdot S_{\text{publication}}$$

- **Target Overlap ($S_{\text{target}}$):** Jaccard index of target binding profiles.
- **Pathway Overlap ($S_{\text{pathway}}$):** Shared biological pathway alignment.
- **Graph Distance ($S_{\text{distance}}$):** Inverse BFS shortest path length ($1 / d$).
- **Clinical Evidence ($S_{\text{clinical}}$):** Clinical trial phase weighting (Phase 1–4).
- **Publication Evidence ($S_{\text{publication}}$):** Log-scaled PubMed co-citation frequency.

### 7.3 Enterprise Persistence Migration Topology

```
Current (v4.0):
   InMemoryGraphBackend (Dict adjacency list in worker memory)
      ▲
      │ Interface Contract (GraphBackend ABC)
      ▼
Future (v4.5+):
   Neo4jGraphBackend (Bolt protocol driver connection to Neo4j Cluster)
```

---

## 8. Deployment & Infrastructure Architecture

### 8.1 Local & Development Topology
Developers run the application directly via Flask development server or standalone Gunicorn WSGI container.

### 8.2 Containerized Production Stack (Nginx + Gunicorn + Redis)

```
┌────────────────────────────────────────────────────────────────────────┐
│                        DOCKER COMPOSE TOPOLOGY                         │
│                                                                        │
│   Nginx Ingress Container (Port 80/443)                                │
│   ├── TLS Termination                                                  │
│   └── Reverse proxy to web container                                   │
│                                                                        │
│   Web Application Container (Port 5000)                                │
│   ├── Gunicorn (4 gthread workers)                                     │
│   └── Shared models/ directory volume                                  │
│                                                                        │
│   Redis Container (Port 6379)                                          │
│   └── Persistent Key-Value Cache Store (DB 0)                          │
└────────────────────────────────────────────────────────────────────────┘
```

### 8.3 Enterprise Cloud & Kubernetes Scaling Blueprint

```
                     Internet Ingress
                            │
                            ▼
               AWS ALB / GCP Cloud Load Balancer
                            │
                            ▼
             Kubernetes Ingress Controller (Nginx)
                            │
            ┌───────────────┴───────────────┐
            ▼                               ▼
    Pod: dtiv-app-1                 Pod: dtiv-app-2
    (Gunicorn Flask)                (Gunicorn Flask)
            │                               │
            └───────────────┬───────────────┘
                            │
                            ▼
               ElastiCache Redis Cluster
```

---

## 9. Telemetry & Observability Architecture

### 9.1 Prometheus Metrics Pipeline
- Exposed at `GET /metrics` via `prometheus_client`.
- Histograms record request latencies across endpoints (`dtv_http_request_duration_seconds`), prediction latency per property (`dtv_prediction_duration_seconds`), and screening duration (`dtv_screening_duration_seconds`).
- Gauges monitor cache hit ratios (`dtv_cache_hit_ratio`), knowledge graph node/edge sizes, and MD ligand RMSD averages.

### 9.2 OpenTelemetry Distributed Tracing
- Initialized in `utils/tracer.py`.
- Instruments Flask controllers and HTTP requests.
- Propagates trace contexts (W3C `traceparent` headers) across external API queries (PubChem, RCSB PDB).

### 9.3 Structured JSON Log Processing
Logs formatted via `utils/logger.py` emit machine-readable JSON lines:

```json
{
  "timestamp": "2026-08-05T00:00:00Z",
  "level": "INFO",
  "logger": "ai.repurposing",
  "message": "Drug repurposing analysis complete",
  "drug": "Aspirin",
  "top_candidate": "Colorectal Cancer",
  "top_confidence": 0.84
}
```

---

## 10. Security & Defense-in-Depth Architecture

### 10.1 Input Sanitization & Payload Boundaries
- **Payload Limit:** `MAX_PAYLOAD_SIZE` (default 2MB) enforced before body parsing.
- **SMILES Validation:** Strings checked for maximum length (500 chars) and parsed via `Chem.MolFromSmiles()`. Invalid SMILES raise `InvalidSmilesError` (422).
- **FASTA Validation:** Sequence characters validated against standard 20 amino acid single-letter codes.

### 10.2 Rate Limiting & Resource Protection
- Enforced by `Flask-Limiter`.
- Standard endpoints: `200 requests/minute`.
- Computationally intensive endpoints (`/simulate-complex`, `/dock-molecule`): `30 requests/minute`.

### 10.3 Enterprise Authentication & Authorization Roadmap
Future v4.5 releases will introduce an OAuth2 / OIDC proxy layer injecting user identity context into request headers for RBAC multi-tenant workspace isolation.

---

## 11. Scalability & Asynchronous Processing Strategy

### 11.1 Horizontal Scaling & Thread Parallelism
- **Stateless Tier:** Flask processes store no session state in memory; any pod can serve any request.
- **Thread Pool:** Virtual screening evaluates 50 targets concurrently using Python `ThreadPoolExecutor`.

### 11.2 Distributed Task Queue Architecture (Celery + Redis / RabbitMQ)

```
Client ──▶ POST /simulate-complex ──▶ Flask Backend ──▶ Enqueue Task ──▶ Redis Task Queue
                                                                               │
                                                                               ▼
Client ◀── 202 Accepted {job_id} ◀────────────────────────────────── Celery Worker Pod
                                                                               │
                                                                               ▼
Client ──▶ GET /simulation/{job_id} ──▶ Returns Status / Results ◀── OpenMM Simulation Exec
```

---

## 12. High Availability, Fault Tolerance & Resilience

### 12.1 Circuit Breaker & Fallback Patterns
- **Redis Outage:** `HybridCacheRepository` catches socket timeouts and degrades to local `InMemoryCacheRepository`.
- **PubChem API Outage:** `pubchem_service.py` catches `requests.RequestException` and returns fallback compound metadata or raises `PubChemAPIError` (502).
- **Missing ML Models:** `model_loader.py` returns `None` and AI modules execute peer-reviewed formulaic fallbacks.

### 12.2 Stateless Application Tier
Containers can be killed, restarted, or rescheduled by Kubernetes without data corruption or lost session state.

---

## 13. System Extension & Plugin Architecture

### 13.1 Plug-and-Play AI Engine Contracts
To add a new molecular docking engine or simulation engine:
1. Subclass `DockingEngine` or `SimulationEngine` ABC.
2. Implement required abstract methods (`dock()` or `run_simulation()`).
3. Register the engine identifier in the corresponding factory selector.
4. Zero changes required to API controllers, schemas, or service routing.

### 13.2 Storage & Model Loader Pluggability
New machine learning models trained on custom datasets are integrated simply by placing a `.joblib` or `.onnx` file into the `models/` directory. `model_loader.py` automatically detects and serves the artifact.

---

## 14. Version Evolution & Incremental Architecture Growth

### 14.1 Milestone Feature Progression (v1.0 $\rightarrow$ v5.0)

```
  v1.0 ──▶ Basic SMILES Visualization & PubChem Lookup
  v2.2 ──▶ Architecture Refactor (Factory pattern, Service layer, Blueprints)
  v2.3 ──▶ Production Hardening (Rate limits, Security headers, Custom exceptions)
  v2.4 ──▶ Performance & Observability (Hybrid Redis, Prometheus, OpenTelemetry)
  v3.0 ──▶ Molecular Intelligence (Descriptors, Lipinski, QED, ECFP4, SMARTS)
  v3.1 ──▶ ADMET Prediction (ESOL, BBB, HIA, Ames, hERG, Bioavailability)
  v3.2 ──▶ Drug-Target Binding Affinity (1172d joint feature vectors, pKd)
  v3.3 ──▶ Multi-Target Virtual Screening (Parallel 50-target panel execution)
  v3.4 ──▶ Molecular Docking & 3D Structural Biology (ETKDGv3, PDB, Pose analysis)
  v3.5 ──▶ Knowledge Graph & Drug Repurposing (Heterogeneous graph, Disease ranking)
  v3.6 ──▶ Molecular Dynamics Simulation (State machine, Trajectory metrics, MM/GBSA)
  v3.7 ──▶ Lead Optimization & SAR Intelligence (SARAnalyzer, MMPA, Murcko, Bioisosteres)
  v4.0 ──▶ Validated ML Models, Production API Specifications, Full Observability Stack
  v4.5 ──▶ Celery Async Queue, React/Vite Single-Page UI, Neo4j Graph Backend
  v5.0 ──▶ Graph Neural Networks (GraphDTA), DiffDock 3D Docking, Cloud SaaS Platform
```

---

## 15. Future Enterprise & Cloud SaaS Vision

### 15.1 React UI, Real ML, OpenMM, Neo4j & Cloud Tenant Isolation
- **Frontend Upgrade:** Rebuild presentation tier using React 18, Vite, TypeScript, TailwindCSS, and NGL Viewer for hardware-accelerated WebGL 3D molecular rendering.
- **Async Architecture:** Full Celery + Redis task queue with WebSocket progress push for multi-nanosecond OpenMM simulations.
- **Enterprise Graph:** Neo4j cluster handling multi-million node biomedical knowledge graphs.
- **Cloud SaaS Isolation:** Multi-tenant PostgreSQL database with row-level security for private drug discovery workspaces and team collaboration.

---

## Architecture Summary & Metadata

### Summary Table

| Architectural Feature | Implementation Strategy |
|---|---|
| Framework Pattern | Flask Application Factory (`create_app()`) |
| Controller Design | Thin Controllers (`api/routes.py`) |
| Service Layer | Orchestrators with caching and metric hooks |
| AI Engine Isolation | Pure Python functions (No Web dependencies) |
| Multi-Tier Caching | `HybridCacheRepository` (Redis $\rightarrow$ Memory failover) |
| Observability | Prometheus (`/metrics`) + OpenTelemetry tracing |
| Testing Strategy | Pytest with $\ge 96\%$ line coverage requirement |
| Containerization | Multi-stage OCI Dockerfile |
| Process Manager | Gunicorn with `gthread` workers & jitter |

### Document Metadata
- **Document Version:** 4.0.0
- **Document Type:** System Architecture Specification
- **Target Coverage Gate:** $\ge 96\%$
- **Total Architectural Sections:** 15
- **Referenced Specifications:** `docs/00_PRD.md`, `docs/01_Technical_Design.md`
- **Recommended Next Document to Create:** `docs/03_API_Specification.md` (Definitive OpenAPI REST API Reference Specification).

### Architecture Glossary
- **ADMET:** Absorption, Distribution, Metabolism, Excretion, and Toxicity.
- **ECFP4:** Extended Connectivity Fingerprint with diameter 4 (Morgan fingerprint radius 2).
- **ESOL:** Estimated Aqueous Solubility (Delaney formula).
- **ETKDGv3:** Experimental-Torsion Distance Geometry with basic knowledge rules (conformer generator).
- **MM/GBSA:** Molecular Mechanics Generalized Born Surface Area (free energy estimation).
- **MMPA:** Matched Molecular Pair Analysis.
- **pKd:** Negative logarithm of dissociation constant ($-\log_{10} K_d$).
- **QED:** Quantitative Estimate of Drug-likeness.
- **SAR:** Structure–Activity Relationship.

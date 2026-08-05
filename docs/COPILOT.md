# AI Drug Discovery Copilot & Research Assistant Architecture (Version 4.5)

## Overview
Version 4.5 introduces the unified **AI Drug Discovery Copilot & Intelligent Research Assistant**, transforming the platform into a commercial-grade autonomous computational drug discovery suite.

---

## 1. Master Workflow Orchestrator (`copilot/orchestrator.py`)

The `CopilotOrchestrator` executes a 14-step automated pipeline from a single Drug Name or SMILES input:

```text
[Input Query] (Drug Name or SMILES)
      │
      ├── 1. Compound Resolution (PubChem REST API)
      ├── 2. RDKit Descriptors Calculation
      ├── 3. Molecular Intelligence & Functional Groups
      ├── 4. Drug-likeness Assessment (Lipinski, Veber, Ghose, QED)
      ├── 5. ADMET ML Predictions (MoleculeNet Random Forest)
      ├── 6. Drug-Target Binding Affinity Prediction
      ├── 7. Multi-Target Virtual Screening Panel
      ├── 8. 3D Structure Preparation & AutoDock Vina Docking
      ├── 9. Knowledge Graph Topological Neighborhood Search
      ├── 10. Multi-Vector Drug Repurposing Indications
      ├── 11. Structure-Activity Relationship (SAR) Mining
      ├── 12. Multi-Objective Lead Optimization
      ├── 13. Research Workspace Project Persistence
      └── 14. Publication-Grade Scientific Report Generation
```

---

## 2. Recommendation & Explanation Engines

- **`RecommendationEngine` (`copilot/recommendation_engine.py`)**: Rule-based, deterministic engine generating priority recommendations (Pharmacokinetics, Safety Alerts, Polypharmacology, Molecular Dynamics, Scaffold Optimization) without external LLM dependencies.
- **`ExplanationEngine` (`copilot/explanation_engine.py`)**: Generates structured explanations linking numerical results directly to their source computational modules.
- **`ResearchAssistantReasoning` (`copilot/reasoning.py`)**: Answers natural language research queries ("What is the best predicted target?", "Why is BBB low?", "What should I optimize?") using verified platform outputs.

---

## 3. REST API Contract (`/api/v1/copilot`)

| Method | Endpoint | Description |
|---|---|---|
| `POST` | `/api/v1/copilot/run` | Execute master Copilot workflow |
| `GET` | `/api/v1/copilot/status/<id>` | Poll execution status and progress |
| `GET` | `/api/v1/copilot/history` | List all past Copilot executions |
| `POST` | `/api/v1/copilot/explain` | Generate module explanations |
| `POST` | `/api/v1/copilot/recommend` | Generate AI recommendations |
| `POST` | `/api/v1/copilot/assistant` | Query Research Assistant Q&A |

---

## 4. Verification & Metrics
- **Prometheus Observability**: `dtv_copilot_duration_seconds`, `dtv_workflow_duration_seconds`, `dtv_workflow_success_total`, `dtv_workflow_failure_total`, `dtv_recommendation_duration_seconds`.
- **Test Suite**: 273 backend tests passing with **95% overall code coverage**.

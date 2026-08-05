# Architecture Overview — Drug-Target Interaction Visualizer

## System Component Topology

```text
[ React 19 Frontend UI ] 
        │
        ▼ HTTP / JSON (/api/v1)
[ Flask API Gateway & Validation Layer ]
        │
        ├──────────────────────┬──────────────────────┬──────────────────────┐
        ▼                      ▼                      ▼                      ▼
[Copilot Orchestrator] [AI ML Inference]      [3D Docking Engine]    [Knowledge Graph]
(orchestrator.py)      (ADMET / Affinity)      (AutoDock Vina)        (Graph Repurposing)
        │                      │                      │                      │
        └──────────────────────┴──────────────────────┴──────────────────────┘
                                       │
                                       ▼
                       [ Hybrid Cache & Project Manager ]
                        (Redis / In-Memory Repository)
```

---

## Key Design Principles
1. **SOLID Architecture**: Decoupled interface repositories, modular AI sub-systems, and clear separation of concerns.
2. **Thread & Cache Safety**: Thread-safe task registries and in-memory fallback guarantees 100% uptime even when Redis is offline.
3. **Model Provenance Transparency**: All prediction payloads include explicit `"model_type"` and `"prediction_source"` metadata.

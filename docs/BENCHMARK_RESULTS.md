# Benchmark Results & System Performance — v1.0.0

## Historical latency estimates

These historical figures have not been independently reproduced for the current release. They are runtime estimates, not predictive-validity benchmarks. The bundled solubility and BBB models use synthetic rule-derived labels, not MoleculeNet datasets. See [model metadata](../models/README.md) and the separate [real affinity baseline report](../validation/REAL_AFFINITY_BASELINE_REPORT.md).

| Component / Workflow | Mean Latency | Throughput | Notes |
|---|---|---|---|
| RDKit Descriptors Calculation | < 4.2 ms | ~240 req/sec | In-memory RDKit C++ wrappers |
| Synthetic solubility / BBB artifact inference | < 12.5 ms | ~80 req/sec | Synthetic rule-derived Random Forest artifacts; no external validation |
| AutoDock Vina Conformer Preparation | < 180 ms | ~5.5 req/sec | ETKDGv3 3D conformer optimization |
| Knowledge Graph Neighborhood Query | < 18 ms | ~55 req/sec | InMemory NetworkX graph engine |
| Copilot 14-Step Master Workflow | ~350 ms | ~2.8 req/sec | Full pipeline execution |
| Repository Cache Hit Lookup | < 1.1 ms | ~900 req/sec | Redis / In-memory hybrid cache |

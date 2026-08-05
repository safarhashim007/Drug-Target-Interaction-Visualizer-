"""
Prometheus metrics registry and telemetry initialization.

Tracks:
- Request counts & HTTP status codes
- Request latency per endpoint
- PubChem API latency
- RDKit calculation processing time
- Cache hits, misses, and hit ratio
- Knowledge Graph query latency, graph size, repurposing latency, and evidence latency
- Molecular dynamics simulation latency, trajectory latency, and stability gauges
"""

from typing import Any

from flask import Flask
from prometheus_client import CONTENT_TYPE_LATEST, Counter, Gauge, Histogram, generate_latest

# ── Metric Definitions ───────────────────────────────────────────────────────
HTTP_REQUEST_COUNT = Counter(
    "dtv_http_requests_total",
    "Total HTTP requests received",
    ["method", "endpoint", "status_code"],
)

HTTP_REQUEST_LATENCY = Histogram(
    "dtv_http_request_duration_seconds",
    "HTTP request latency in seconds",
    ["endpoint"],
    buckets=(0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1.0, 2.5, 5.0, 10.0),
)

PUBCHEM_LATENCY = Histogram(
    "dtv_pubchem_request_duration_seconds",
    "External PubChem API call latency in seconds",
    ["operation"],
    buckets=(0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0),
)

RDKIT_LATENCY = Histogram(
    "dtv_rdkit_processing_duration_seconds",
    "RDKit molecular processing latency in seconds",
    ["operation"],
    buckets=(0.001, 0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1.0),
)

CACHE_HITS = Counter("dtv_cache_hits_total", "Total cache hits", ["backend"])
CACHE_MISSES = Counter("dtv_cache_misses_total", "Total cache misses", ["backend"])
CACHE_HIT_RATIO_GAUGE = Gauge("dtv_cache_hit_ratio", "Cache hit ratio", ["backend"])

MODEL_LOAD_LATENCY = Histogram(
    "dtv_model_load_duration_seconds",
    "ML model loading duration in seconds",
    ["model_name"],
    buckets=(0.001, 0.005, 0.01, 0.05, 0.1, 0.5, 1.0, 2.5),
)

PREDICTION_LATENCY = Histogram(
    "dtv_prediction_duration_seconds",
    "ADMET ML inference latency in seconds",
    ["property"],
    buckets=(0.001, 0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1.0),
)

TARGETS_SCREENED_COUNTER = Counter(
    "dtv_targets_screened_total",
    "Total target proteins screened across virtual screening panels",
)

SCREENING_LATENCY = Histogram(
    "dtv_screening_duration_seconds",
    "Multi-target virtual screening duration in seconds",
    buckets=(0.01, 0.05, 0.1, 0.25, 0.5, 1.0, 2.5, 5.0),
)

DOCKING_LATENCY = Histogram(
    "dtv_docking_duration_seconds",
    "Molecular docking simulation duration in seconds",
    buckets=(0.01, 0.05, 0.1, 0.25, 0.5, 1.0, 2.5, 5.0, 10.0),
)

STRUCTURE_RETRIEVAL_LATENCY = Histogram(
    "dtv_structure_retrieval_duration_seconds",
    "3D PDB structure retrieval duration in seconds",
    buckets=(0.01, 0.05, 0.1, 0.25, 0.5, 1.0, 2.5, 5.0),
)

GRAPH_QUERY_LATENCY = Histogram(
    "dtv_graph_query_duration_seconds",
    "Biomedical Knowledge Graph query duration in seconds",
    buckets=(0.001, 0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1.0),
)

REPURPOSING_LATENCY = Histogram(
    "dtv_repurposing_duration_seconds",
    "Drug repurposing analysis duration in seconds",
    buckets=(0.01, 0.05, 0.1, 0.25, 0.5, 1.0, 2.5, 5.0),
)

EVIDENCE_LATENCY = Histogram(
    "dtv_evidence_generation_duration_seconds",
    "Deterministic scientific evidence generation duration in seconds",
    buckets=(0.0005, 0.001, 0.005, 0.01, 0.025, 0.05, 0.1),
)

GRAPH_NODES_GAUGE = Gauge("dtv_knowledge_graph_nodes_total", "Total nodes in Knowledge Graph")
GRAPH_EDGES_GAUGE = Gauge("dtv_knowledge_graph_edges_total", "Total edges in Knowledge Graph")

SIMULATION_LATENCY = Histogram(
    "dtv_simulation_duration_seconds",
    "Molecular dynamics simulation execution latency in seconds",
    buckets=(0.01, 0.05, 0.1, 0.25, 0.5, 1.0, 2.5, 5.0, 10.0),
)

TRAJECTORY_LATENCY = Histogram(
    "dtv_trajectory_analysis_duration_seconds",
    "Trajectory analysis duration in seconds",
    buckets=(0.001, 0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1.0),
)

PREPARATION_LATENCY = Histogram(
    "dtv_simulation_prep_duration_seconds",
    "Force field and system topology preparation latency in seconds",
    buckets=(0.001, 0.005, 0.01, 0.05, 0.1, 0.5),
)

AVERAGE_RMSD_GAUGE = Gauge(
    "dtv_simulation_average_rmsd", "Average ligand RMSD in Å across simulations"
)
AVERAGE_SIMULATION_TIME_GAUGE = Gauge(
    "dtv_simulation_duration_ns", "Average simulation duration in nanoseconds"
)

# ── v3.7 Lead Optimization & SAR Metrics ─────────────────────────────────────
SAR_LATENCY = Histogram(
    "dtv_sar_duration_seconds",
    "SAR analysis duration in seconds",
    buckets=(0.001, 0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1.0),
)

OPTIMIZATION_LATENCY = Histogram(
    "dtv_optimization_duration_seconds",
    "Lead optimization duration in seconds",
    buckets=(0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1.0, 2.5),
)

BIOISOSTERE_LATENCY = Histogram(
    "dtv_bioisostere_duration_seconds",
    "Bioisostere replacement suggestion duration in seconds",
    buckets=(0.001, 0.005, 0.01, 0.025, 0.05, 0.1, 0.25),
)

AVERAGE_OPTIMIZATION_SCORE = Gauge(
    "dtv_average_optimization_score", "Average multi-objective lead optimization score"
)

# ── Copilot & Assistant Metrics ────────────────────────────────────────────────
COPILOT_LATENCY = Histogram(
    "dtv_copilot_duration_seconds",
    "Copilot master workflow duration in seconds",
    buckets=(0.05, 0.1, 0.25, 0.5, 1.0, 2.5, 5.0, 10.0),
)

WORKFLOW_DURATION = Histogram(
    "dtv_workflow_duration_seconds",
    "Workflow execution time in seconds",
    buckets=(0.05, 0.1, 0.25, 0.5, 1.0, 2.5, 5.0, 10.0),
)

WORKFLOW_SUCCESS = Counter("dtv_workflow_success_total", "Total successful workflow executions")
WORKFLOW_FAILURE = Counter("dtv_workflow_failure_total", "Total failed workflow executions")

RECOMMENDATION_LATENCY = Histogram(
    "dtv_recommendation_duration_seconds",
    "AI recommendation generation duration in seconds",
    buckets=(0.001, 0.005, 0.01, 0.05, 0.1, 0.25),
)


def init_metrics(app: Flask) -> None:
    """Initialize Prometheus metrics exporter route GET /metrics on Flask app."""

    @app.route("/metrics")
    def metrics_endpoint() -> Any:
        """Prometheus metrics scrape endpoint."""
        from ai.graph_builder import get_global_knowledge_graph
        from repository.cache_repository import global_cache

        # Update cache gauge metric
        m = global_cache.get_metrics()
        CACHE_HIT_RATIO_GAUGE.labels(backend=m.get("backend", "unknown")).set(
            m.get("hit_ratio", 0.0)
        )

        # Update Knowledge Graph size gauges
        try:
            graph_backend = get_global_knowledge_graph()
            GRAPH_NODES_GAUGE.set(len(graph_backend.get_all_nodes()))
            GRAPH_EDGES_GAUGE.set(len(graph_backend.get_edges()))
        except Exception:
            pass

        return app.response_class(generate_latest(), mimetype=CONTENT_TYPE_LATEST)

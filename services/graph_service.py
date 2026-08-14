"""
Graph Service Layer orchestrating Knowledge Graph queries, caching, and export.

Connects REST API controllers to underlying AI repurposing engines and graph
algorithm modules while enforcing repository caching using Redis / Hybrid cache.
"""

from typing import Any, Dict, Optional, cast

from ai.disease_database import get_disease_db
from ai.drug_database import get_drug_db
from ai.graph_algorithms import graph_statistics, to_cytoscape
from ai.graph_builder import get_global_knowledge_graph
from ai.knowledge_graph import GraphBackend
from ai.repurposing import repurpose_drug
from repository.cache_repository import global_cache
from utils.logger import get_logger, log_structured
from utils.metrics import EVIDENCE_LATENCY, GRAPH_QUERY_LATENCY, REPURPOSING_LATENCY

logger = get_logger(__name__)


def get_repurposing_analysis(
    drug_input: str,
    top_n: int = 5,
    backend: Optional[GraphBackend] = None,
) -> Dict[str, Any]:
    """
    Service entry point for drug repurposing with Redis / Hybrid repository caching.

    Args:
        drug_input: Drug title or SMILES.
        top_n: Maximum candidate indications count.
        backend: Optional custom graph backend.

    Returns:
        Structured repurposing dictionary.
    """
    clean_input = drug_input.strip()
    cache_key = f"repurpose:{clean_input}:{top_n}"

    cached = global_cache.get(cache_key)
    if cached is not None and isinstance(cached, dict):
        log_structured(logger, 10, "Cache hit for drug repurposing", query=clean_input)
        return cast(Dict[str, Any], cached)

    with REPURPOSING_LATENCY.time():
        with EVIDENCE_LATENCY.time():
            result = repurpose_drug(clean_input, top_n=top_n, backend=backend)

    global_cache.set(cache_key, result, ttl=3600)
    return cast(Dict[str, Any], result)


def get_drug_network_graph(
    drug_query: str,
    depth: int = 2,
    backend: Optional[GraphBackend] = None,
) -> Dict[str, Any]:
    """
    Retrieve Cytoscape.js compatible neighborhood graph for a specified drug.

    Args:
        drug_query: Drug name or query.
        depth: Traversal depth (default 2).
        backend: Optional custom graph backend.

    Returns:
        Cytoscape JSON payload dictionary.
    """
    if backend is None:
        backend = get_global_knowledge_graph()

    clean_drug = drug_query.strip()
    drug_db = get_drug_db()
    drug_record = drug_db.get_drug(clean_drug)
    drug_name = drug_record.name if drug_record else clean_drug
    node_id = f"DRUG:{drug_name}"

    cache_key = f"drug_net:{node_id}:{depth}"
    cached = global_cache.get(cache_key)
    if cached is not None and isinstance(cached, dict):
        log_structured(logger, 10, "Cache hit for drug network graph", drug=drug_name)
        return cast(Dict[str, Any], cached)

    with GRAPH_QUERY_LATENCY.time():
        cy_graph = to_cytoscape(backend, root_node_id=node_id, depth=depth)

    global_cache.set(cache_key, cy_graph, ttl=3600)
    return cy_graph


def get_disease_network_graph(
    disease_query: str,
    depth: int = 2,
    backend: Optional[GraphBackend] = None,
) -> Dict[str, Any]:
    """
    Retrieve Cytoscape.js compatible neighborhood graph for a specified disease.

    Args:
        disease_query: Disease title or query.
        depth: Traversal depth (default 2).
        backend: Optional custom graph backend.

    Returns:
        Cytoscape JSON payload dictionary.
    """
    if backend is None:
        backend = get_global_knowledge_graph()

    clean_disease = disease_query.strip()
    disease_db = get_disease_db()
    disease_record = disease_db.get_disease(clean_disease)
    disease_name = disease_record.name if disease_record else clean_disease
    node_id = f"DISEASE:{disease_name}"

    cache_key = f"disease_net:{node_id}:{depth}"
    cached = global_cache.get(cache_key)
    if cached is not None and isinstance(cached, dict):
        log_structured(logger, 10, "Cache hit for disease network graph", disease=disease_name)
        return cast(Dict[str, Any], cached)

    with GRAPH_QUERY_LATENCY.time():
        cy_graph = to_cytoscape(backend, root_node_id=node_id, depth=depth)

    global_cache.set(cache_key, cy_graph, ttl=3600)
    return cy_graph


def get_graph_stats(backend: Optional[GraphBackend] = None) -> Dict[str, Any]:
    """
    Retrieve global topological graph statistics with caching.

    Returns:
        Graph statistics dictionary.
    """
    if backend is None:
        backend = get_global_knowledge_graph()

    cache_key = "graph_stats"
    cached = global_cache.get(cache_key)
    if cached is not None and isinstance(cached, dict):
        return cast(Dict[str, Any], cached)

    with GRAPH_QUERY_LATENCY.time():
        stats = graph_statistics(backend)

    stats["total_nodes"] = stats.get("nodes", 0)
    stats["total_edges"] = stats.get("edges", 0)
    stats["node_type_counts"] = stats.get("node_breakdown", {})
    stats["graph_engine"] = "InMemoryBackend"
    stats["graph_version"] = "v2.4.0"
    stats["version"] = "v2.4.0"

    global_cache.set(cache_key, stats, ttl=300)
    return stats

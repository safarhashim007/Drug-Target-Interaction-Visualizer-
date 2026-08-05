"""
Independent Graph Algorithms and Visualization Generators.

Provides storage-decoupled implementations of BFS shortest path, neighborhood
expansion, subgraph extraction, topological centrality metrics, graph statistics,
and Cytoscape.js export formatting.
"""

from collections import deque
from typing import Any, Dict, List, Optional, Set

from ai.knowledge_graph import GraphBackend, Node


def shortest_path(backend: GraphBackend, source_id: str, target_id: str) -> List[str]:
    """
    Compute unweighted shortest path between source_id and target_id using BFS.

    Args:
        backend: GraphBackend storage instance.
        source_id: Unique starting node ID.
        target_id: Unique destination node ID.

    Returns:
        List of node IDs forming the shortest path, or empty list if no path exists.
    """
    if not backend.has_node(source_id) or not backend.has_node(target_id):
        return []

    if source_id == target_id:
        return [source_id]

    queue = deque([[source_id]])
    visited: Set[str] = {source_id}

    while queue:
        path = queue.popleft()
        current_id = path[-1]

        neighbors = backend.get_neighbors(current_id)
        for neighbor in neighbors:
            if neighbor.node_id == target_id:
                return path + [target_id]

            if neighbor.node_id not in visited:
                visited.add(neighbor.node_id)
                queue.append(path + [neighbor.node_id])

    return []


def query_neighbors(
    backend: GraphBackend,
    node_id: str,
    edge_type: Optional[str] = None,
    node_type: Optional[str] = None,
) -> List[Node]:
    """Query adjacent nodes connected to node_id matching optional filters."""
    return backend.get_neighbors(node_id, edge_type=edge_type, node_type=node_type)


def subgraph(backend: GraphBackend, node_ids: List[str]) -> Dict[str, Any]:
    """
    Extract induced subgraph containing specified node_ids and inter-node edges.

    Args:
        backend: GraphBackend storage instance.
        node_ids: List of target node IDs.

    Returns:
        Dict with keys: 'nodes', 'edges'.
    """
    target_set = set(node_ids)
    nodes: List[Dict[str, Any]] = []
    edges: List[Dict[str, Any]] = []

    for nid in target_set:
        node = backend.get_node(nid)
        if node:
            nodes.append(
                {
                    "node_id": node.node_id,
                    "name": node.name,
                    "node_type": node.node_type,
                    "properties": node.properties,
                }
            )

    seen_edges = set()
    for nid in target_set:
        for edge in backend.get_edges(nid):
            if edge.target_id in target_set:
                key = tuple(sorted([edge.source_id, edge.target_id])) + (edge.edge_type,)
                if key not in seen_edges:
                    seen_edges.add(key)
                    edges.append(
                        {
                            "source_id": edge.source_id,
                            "target_id": edge.target_id,
                            "edge_type": edge.edge_type,
                            "provenance": {
                                "source": edge.provenance.source,
                                "confidence": edge.provenance.confidence,
                                "evidence_type": edge.provenance.evidence_type,
                            },
                        }
                    )

    return {"nodes": nodes, "edges": edges}


def closeness_centrality(backend: GraphBackend, node_id: str) -> float:
    """Compute closeness centrality score for a given node_id."""
    if not backend.has_node(node_id):
        return 0.0

    all_nodes = backend.get_all_nodes()
    total_nodes = len(all_nodes)
    if total_nodes <= 1:
        return 0.0

    total_dist = 0
    reached = 0

    for target in all_nodes:
        if target.node_id == node_id:
            continue
        sp = shortest_path(backend, node_id, target.node_id)
        if sp:
            dist = len(sp) - 1
            total_dist += dist
            reached += 1

    if reached == 0 or total_dist == 0:
        return 0.0

    return reached / total_dist


def graph_statistics(backend: GraphBackend) -> Dict[str, Any]:
    """
    Calculate global topological statistics for the Knowledge Graph.

    Returns:
        Dict containing total nodes, edges, node type counts, edge type counts,
        connected components count, average degree, and graph density.
    """
    all_nodes = backend.get_all_nodes()
    all_edges = backend.get_edges()

    total_nodes = len(all_nodes)
    total_edges = len(all_edges)

    node_type_counts: Dict[str, int] = {}
    for node in all_nodes:
        node_type_counts[node.node_type] = node_type_counts.get(node.node_type, 0) + 1

    edge_type_counts: Dict[str, int] = {}
    for edge in all_edges:
        edge_type_counts[edge.edge_type] = edge_type_counts.get(edge.edge_type, 0) + 1

    # Compute Connected Components via BFS
    visited: Set[str] = set()
    components_count = 0

    for node in all_nodes:
        if node.node_id not in visited:
            components_count += 1
            queue = deque([node.node_id])
            visited.add(node.node_id)
            while queue:
                curr = queue.popleft()
                for neighbor in backend.get_neighbors(curr):
                    if neighbor.node_id not in visited:
                        visited.add(neighbor.node_id)
                        queue.append(neighbor.node_id)

    avg_degree = (2.0 * total_edges / total_nodes) if total_nodes > 0 else 0.0
    max_possible_edges = (total_nodes * (total_nodes - 1)) / 2.0 if total_nodes > 1 else 1.0
    density = (total_edges / max_possible_edges) if max_possible_edges > 0 else 0.0

    return {
        "nodes": total_nodes,
        "edges": total_edges,
        "node_breakdown": node_type_counts,
        "edge_breakdown": edge_type_counts,
        "connected_components": components_count,
        "average_degree": round(avg_degree, 4),
        "density": round(density, 6),
    }


def to_cytoscape(
    backend: GraphBackend,
    root_node_id: Optional[str] = None,
    depth: int = 2,
) -> Dict[str, Any]:
    """
    Generate Cytoscape.js compatible JSON payload for visualization.

    Args:
        backend: GraphBackend storage instance.
        root_node_id: Optional root node ID to scope neighborhood export.
        depth: Traversal depth for neighborhood scoping (default 2).

    Returns:
        Dict with keys: 'elements' (nodes, edges), 'groups', 'metadata', 'layout'.
    """
    if root_node_id and backend.has_node(root_node_id):
        # Scope neighborhood export using BFS up to depth
        visited_nodes: Set[str] = {root_node_id}
        queue = deque([(root_node_id, 0)])

        while queue:
            curr_id, curr_d = queue.popleft()
            if curr_d < depth:
                for n in backend.get_neighbors(curr_id):
                    if n.node_id not in visited_nodes:
                        visited_nodes.add(n.node_id)
        nodes_to_export: List[Node] = []
        for nid in visited_nodes:
            fetched_node = backend.get_node(nid)
            if fetched_node is not None:
                nodes_to_export.append(fetched_node)
    else:
        nodes_to_export = backend.get_all_nodes()

    export_node_ids = {n.node_id for n in nodes_to_export if n}

    cy_nodes = []
    groups: Dict[str, int] = {}

    for node in nodes_to_export:
        if not node:
            continue
        cy_nodes.append(
            {
                "data": {
                    "id": node.node_id,
                    "label": node.name,
                    "type": node.node_type,
                    "group": node.node_type,
                    "properties": node.properties,
                }
            }
        )
        groups[node.node_type] = groups.get(node.node_type, 0) + 1

    cy_edges = []
    seen_edges = set()

    for nid in export_node_ids:
        for edge in backend.get_edges(nid):
            if edge.target_id in export_node_ids:
                edge_key = (edge.source_id, edge.target_id, edge.edge_type)
                reverse_key = (edge.target_id, edge.source_id, edge.edge_type)
                if edge_key not in seen_edges and reverse_key not in seen_edges:
                    seen_edges.add(edge_key)
                    cy_edges.append(
                        {
                            "data": {
                                "id": f"{edge.source_id}->{edge.target_id}:{edge.edge_type}",
                                "source": edge.source_id,
                                "target": edge.target_id,
                                "type": edge.edge_type,
                                "weight": edge.provenance.confidence,
                                "provenance": {
                                    "source": edge.provenance.source,
                                    "confidence": edge.provenance.confidence,
                                    "evidence_type": edge.provenance.evidence_type,
                                    "pmids": edge.provenance.pmids,
                                },
                            }
                        }
                    )

    return {
        "elements": {
            "nodes": cy_nodes,
            "edges": cy_edges,
        },
        "groups": groups,
        "metadata": {
            "total_nodes": len(cy_nodes),
            "total_edges": len(cy_edges),
            "root_node": root_node_id,
            "depth": depth if root_node_id else None,
        },
        "layout": {"name": "cose", "animate": False, "padding": 10},
    }

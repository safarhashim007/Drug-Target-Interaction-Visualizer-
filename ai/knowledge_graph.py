"""
Heterogeneous Biomedical Knowledge Graph Core Architecture and Abstract Graph Backend.

Defines Node, Edge, Provenance Metadata models, and the abstract GraphBackend
interface with an in-memory implementation supporting:
Node Types: Drug, Target, Disease, Pathway, ClinicalTrial, Publication
Edge Types: Drug->Target, Target->Disease, Drug->Disease, Disease->Pathway, Drug->ClinicalTrial, Drug->Publication
"""

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Set


@dataclass
class EdgeProvenance:
    """Provenance metadata tracking relationship origin and scientific evidence."""

    source: str = "Biomedical Database"
    evidence_type: str = "experimental"
    confidence: float = 1.0
    pmids: List[str] = field(default_factory=list)
    nct_ids: List[str] = field(default_factory=list)
    last_updated: str = field(default_factory=lambda: datetime.now(timezone.utc).isoformat())


@dataclass
class Node:
    """Standardized graph node representing a biomedical entity."""

    node_id: str
    node_type: str
    name: str
    properties: Dict[str, Any] = field(default_factory=dict)


@dataclass
class Edge:
    """Standardized directed graph edge connecting two nodes with provenance."""

    source_id: str
    target_id: str
    edge_type: str
    properties: Dict[str, Any] = field(default_factory=dict)
    provenance: EdgeProvenance = field(default_factory=EdgeProvenance)


class GraphBackend(ABC):
    """Abstract interface for Knowledge Graph storage backends."""

    @abstractmethod
    def add_node(self, node: Node) -> None:
        """Insert or update a node in the graph."""
        pass

    @abstractmethod
    def add_edge(self, edge: Edge) -> None:
        """Insert or update an edge in the graph."""
        pass

    @abstractmethod
    def get_node(self, node_id: str) -> Optional[Node]:
        """Fetch a node by node_id."""
        pass

    @abstractmethod
    def has_node(self, node_id: str) -> bool:
        """Check if node exists in graph."""
        pass

    @abstractmethod
    def get_neighbors(
        self,
        node_id: str,
        edge_type: Optional[str] = None,
        node_type: Optional[str] = None,
    ) -> List[Node]:
        """Query adjacent connected nodes matching type filters."""
        pass

    @abstractmethod
    def get_edges(self, node_id: Optional[str] = None) -> List[Edge]:
        """Fetch edges associated with a node or all edges if node_id is None."""
        pass

    @abstractmethod
    def get_all_nodes(self, node_type: Optional[str] = None) -> List[Node]:
        """Return all nodes, optionally filtered by node_type."""
        pass

    @abstractmethod
    def clear(self) -> None:
        """Remove all nodes and edges from the graph."""
        pass


class InMemoryGraphBackend(GraphBackend):
    """In-memory adjacency graph storage backend."""

    def __init__(self) -> None:
        self._nodes: Dict[str, Node] = {}
        self._adjacency: Dict[str, Set[str]] = {}
        self._edges: Dict[str, List[Edge]] = {}

    def add_node(self, node: Node) -> None:
        self._nodes[node.node_id] = node
        if node.node_id not in self._adjacency:
            self._adjacency[node.node_id] = set()
            self._edges[node.node_id] = []

    def add_edge(self, edge: Edge) -> None:
        if edge.source_id not in self._nodes or edge.target_id not in self._nodes:
            raise KeyError(
                f"Both source node {edge.source_id} and target node {edge.target_id} must exist before adding edge."
            )

        self._adjacency[edge.source_id].add(edge.target_id)
        self._adjacency[edge.target_id].add(edge.source_id)

        self._edges[edge.source_id].append(edge)
        # Add reciprocal reference to target for undirected neighborhood traversal
        reciprocal = Edge(
            source_id=edge.target_id,
            target_id=edge.source_id,
            edge_type=edge.edge_type,
            properties=edge.properties,
            provenance=edge.provenance,
        )
        self._edges[edge.target_id].append(reciprocal)

    def get_node(self, node_id: str) -> Optional[Node]:
        return self._nodes.get(node_id)

    def has_node(self, node_id: str) -> bool:
        return node_id in self._nodes

    def get_neighbors(
        self,
        node_id: str,
        edge_type: Optional[str] = None,
        node_type: Optional[str] = None,
    ) -> List[Node]:
        if node_id not in self._nodes:
            return []

        neighbors: List[Node] = []
        seen = set()

        for edge in self._edges.get(node_id, []):
            if edge_type and edge.edge_type.lower() != edge_type.lower():
                continue
            target_node = self._nodes.get(edge.target_id)
            if target_node:
                if node_type and target_node.node_type.lower() != node_type.lower():
                    continue
                if target_node.node_id not in seen:
                    seen.add(target_node.node_id)
                    neighbors.append(target_node)

        return neighbors

    def get_edges(self, node_id: Optional[str] = None) -> List[Edge]:
        if node_id is not None:
            return list(self._edges.get(node_id, []))

        # Return unique directed edges across entire graph
        unique_edges: List[Edge] = []
        seen = set()
        for edge_list in self._edges.values():
            for edge in edge_list:
                key = (edge.source_id, edge.target_id, edge.edge_type)
                if key not in seen:
                    seen.add(key)
                    unique_edges.append(edge)
        return unique_edges

    def get_all_nodes(self, node_type: Optional[str] = None) -> List[Node]:
        if node_type is None:
            return list(self._nodes.values())
        return [
            node for node in self._nodes.values() if node.node_type.lower() == node_type.lower()
        ]

    def clear(self) -> None:
        self._nodes.clear()
        self._adjacency.clear()
        self._edges.clear()

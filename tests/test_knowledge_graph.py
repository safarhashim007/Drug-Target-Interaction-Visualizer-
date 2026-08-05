"""
Unit tests for Biomedical Knowledge Graph core, algorithms, and graph builder.
"""

import pytest

from ai.graph_algorithms import (
    closeness_centrality,
    graph_statistics,
    query_neighbors,
    shortest_path,
    subgraph,
    to_cytoscape,
)
from ai.graph_builder import GraphBuilder, get_global_knowledge_graph
from ai.knowledge_graph import Edge, EdgeProvenance, InMemoryGraphBackend, Node


class TestKnowledgeGraphCore:
    """Tests for Node, Edge, Provenance, and InMemoryGraphBackend."""

    def test_node_creation(self) -> None:
        node = Node(
            node_id="DRUG:Test", node_type="Drug", name="TestDrug", properties={"smiles": "C"}
        )
        assert node.node_id == "DRUG:Test"
        assert node.node_type == "Drug"
        assert node.name == "TestDrug"
        assert node.properties["smiles"] == "C"

    def test_edge_and_provenance(self) -> None:
        prov = EdgeProvenance(source="ChEMBL", confidence=0.9, pmids=["12345"])
        edge = Edge(source_id="A", target_id="B", edge_type="Drug->Target", provenance=prov)
        assert edge.source_id == "A"
        assert edge.target_id == "B"
        assert edge.provenance.confidence == 0.9
        assert "12345" in edge.provenance.pmids

    def test_in_memory_backend_operations(self) -> None:
        backend = InMemoryGraphBackend()
        n1 = Node("DRUG:A", "Drug", "DrugA")
        n2 = Node("TARGET:T1", "Target", "T1")
        backend.add_node(n1)
        backend.add_node(n2)

        assert backend.has_node("DRUG:A")
        assert backend.has_node("TARGET:T1")
        assert not backend.has_node("NONEXISTENT")
        assert backend.get_node("DRUG:A") == n1

        edge = Edge("DRUG:A", "TARGET:T1", "Drug->Target")
        backend.add_edge(edge)

        neighbors = backend.get_neighbors("DRUG:A")
        assert len(neighbors) == 1
        assert neighbors[0].node_id == "TARGET:T1"

        all_edges = backend.get_edges()
        assert len(all_edges) >= 1

        all_nodes = backend.get_all_nodes("Drug")
        assert len(all_nodes) == 1

        backend.clear()
        assert len(backend.get_all_nodes()) == 0

    def test_add_edge_missing_nodes_raises_key_error(self) -> None:
        backend = InMemoryGraphBackend()
        edge = Edge("MISSING1", "MISSING2", "Drug->Target")
        with pytest.raises(KeyError):
            backend.add_edge(edge)


class TestGraphBuilder:
    """Tests for GraphBuilder ingestion pipeline."""

    def test_graph_builder_ingestion(self) -> None:
        builder = GraphBuilder()
        backend = builder.build_graph()

        assert len(backend.get_all_nodes("Drug")) > 0
        assert len(backend.get_all_nodes("Disease")) > 0
        assert len(backend.get_all_nodes("Pathway")) > 0
        assert len(backend.get_all_nodes("Target")) > 0
        assert len(backend.get_all_nodes("ClinicalTrial")) > 0
        assert len(backend.get_all_nodes("Publication")) > 0

        metadata = builder.get_metadata()
        assert metadata["graph_version"] == "3.5.0"

    def test_global_knowledge_graph_singleton(self) -> None:
        graph = get_global_knowledge_graph()
        assert len(graph.get_all_nodes()) > 10
        assert len(graph.get_edges()) > 10


class TestGraphAlgorithms:
    """Tests for graph shortest path, centrality, subgraph, statistics, and Cytoscape export."""

    def test_shortest_path(self) -> None:
        graph = get_global_knowledge_graph()
        # Path Aspirin (Drug) -> COX1 (Target) -> Colorectal Cancer (Disease)
        path = shortest_path(graph, "DRUG:Aspirin", "DISEASE:Colorectal Cancer")
        assert len(path) > 0
        assert path[0] == "DRUG:Aspirin"
        assert path[-1] == "DISEASE:Colorectal Cancer"

    def test_shortest_path_same_node(self) -> None:
        graph = get_global_knowledge_graph()
        path = shortest_path(graph, "DRUG:Aspirin", "DRUG:Aspirin")
        assert path == ["DRUG:Aspirin"]

    def test_shortest_path_nonexistent_returns_empty(self) -> None:
        graph = get_global_knowledge_graph()
        path = shortest_path(graph, "DRUG:Aspirin", "NONEXISTENT")
        assert path == []

    def test_query_neighbors_filters(self) -> None:
        graph = get_global_knowledge_graph()
        targets = query_neighbors(graph, "DRUG:Aspirin", node_type="Target")
        assert len(targets) > 0
        assert all(t.node_type == "Target" for t in targets)

    def test_subgraph_extraction(self) -> None:
        graph = get_global_knowledge_graph()
        node_ids = ["DRUG:Aspirin", "TARGET:COX1", "DISEASE:Colorectal Cancer"]
        sub = subgraph(graph, node_ids)
        assert len(sub["nodes"]) == 3
        assert len(sub["edges"]) >= 2

    def test_closeness_centrality(self) -> None:
        graph = get_global_knowledge_graph()
        cc = closeness_centrality(graph, "DRUG:Aspirin")
        assert 0.0 < cc <= 1.0

        assert closeness_centrality(graph, "NONEXISTENT") == 0.0

    def test_graph_statistics(self) -> None:
        graph = get_global_knowledge_graph()
        stats = graph_statistics(graph)
        assert stats["nodes"] > 10
        assert stats["edges"] > 10
        assert stats["connected_components"] >= 1
        assert stats["average_degree"] > 0.0
        assert stats["density"] >= 0.0

    def test_to_cytoscape_export(self) -> None:
        graph = get_global_knowledge_graph()
        cy = to_cytoscape(graph, root_node_id="DRUG:Aspirin", depth=2)
        assert "elements" in cy
        assert "nodes" in cy["elements"]
        assert "edges" in cy["elements"]
        assert len(cy["elements"]["nodes"]) > 0
        assert cy["metadata"]["root_node"] == "DRUG:Aspirin"

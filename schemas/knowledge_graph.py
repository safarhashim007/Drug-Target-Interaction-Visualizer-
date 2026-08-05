"""
Schemas for Knowledge Graph API endpoints.
"""

from dataclasses import dataclass, field
from typing import Any, Dict, List


@dataclass
class GraphStatisticsSchema:
    """Response schema for GET /api/v1/graph-statistics."""

    nodes: int
    edges: int
    connected_components: int
    average_degree: float
    density: float
    node_breakdown: Dict[str, int] = field(default_factory=dict)
    edge_breakdown: Dict[str, int] = field(default_factory=dict)


@dataclass
class CytoscapeGraphSchema:
    """Cytoscape.js compatible JSON payload schema."""

    elements: Dict[str, List[Dict[str, Any]]]
    groups: Dict[str, int]
    metadata: Dict[str, Any]
    layout: Dict[str, Any]

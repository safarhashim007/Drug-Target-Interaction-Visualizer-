"""
Schemas for Drug Repurposing API endpoints.
"""

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional


@dataclass
class RepurposeRequestSchema:
    """Request schema for POST /api/v1/repurpose-drug."""

    drug: str
    top_n: Optional[int] = 5


@dataclass
class CandidateDiseaseSchema:
    """Candidate disease entry schema."""

    name: str
    confidence: float
    evidence_score: float
    targets: List[str] = field(default_factory=list)
    pathways: List[str] = field(default_factory=list)
    ontology_id: str = "N/A"
    category: str = "General"
    score_breakdown: Optional[Dict[str, float]] = None


@dataclass
class RepurposeResponseSchema:
    """Response schema for POST /api/v1/repurpose-drug."""

    drug: Dict[str, Any]
    candidate_diseases: List[CandidateDiseaseSchema]
    summary: str

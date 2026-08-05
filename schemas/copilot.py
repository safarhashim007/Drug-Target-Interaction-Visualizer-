"""
Pydantic/Dataclass response and request schemas for Version 4.5 AI Copilot.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any, Dict, List, Optional


@dataclass
class CopilotRunRequest:
    """Request schema for initiating a Copilot master workflow."""

    smiles_or_name: str
    target_symbol: str = "EGFR"
    async_mode: bool = False

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class WorkflowProgress:
    """Progress status representation for workflow execution."""

    workflow_id: str
    status: str  # Queued, Running, Completed, Failed, Cancelled
    progress_percent: int
    current_step: str
    completed_steps: List[str] = field(default_factory=list)
    start_time: str = ""
    end_time: Optional[str] = None
    error: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class CopilotRunResponse:
    """Unified master workflow result response schema."""

    workflow_id: str
    input_query: str
    resolved_smiles: str
    descriptors: Dict[str, Any]
    molecular_intelligence: Dict[str, Any]
    admet: Dict[str, Any]
    binding_affinity: Dict[str, Any]
    virtual_screening: Dict[str, Any]
    docking: Dict[str, Any]
    knowledge_graph: Dict[str, Any]
    repurposing: Dict[str, Any]
    lead_optimization: Dict[str, Any]
    recommendations: List[Dict[str, Any]]
    explanations: List[Dict[str, Any]]
    unified_report: Dict[str, Any]
    execution_time_seconds: float
    status: str = "Completed"

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)

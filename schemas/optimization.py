"""
Optimization Response Schema dataclasses.
"""

from dataclasses import asdict, dataclass
from typing import Any, Dict, List


@dataclass
class OptimizationResponse:
    """Schema for /api/v1/optimize-lead response."""

    baseline: Dict[str, Any]
    candidates: List[Dict[str, Any]]
    recommendations: List[Dict[str, Any]]
    sar_analysis: Dict[str, Any]
    scaffold: Dict[str, Any]
    summary: str

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)

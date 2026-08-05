"""
Binding Affinity Response Schema dataclass.

Provides structured builders for /api/v1/predict-affinity response payload.
"""

from dataclasses import asdict, dataclass
from typing import Any, Dict


@dataclass
class BindingAffinityResponse:
    """Schema for /api/v1/predict-affinity response."""

    protein: Dict[str, Any]
    molecule: Dict[str, Any]
    interaction: Dict[str, Any]
    prediction: Dict[str, Any]
    summary: str

    def to_dict(self) -> Dict[str, Any]:
        """Convert response object to dictionary."""
        return asdict(self)

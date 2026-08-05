"""
ADMET Response Schema dataclass.

Provides structured builders for /api/v1/predict-admet response payload.
"""

from dataclasses import asdict, dataclass
from typing import Any, Dict


@dataclass
class ADMETResponse:
    """Schema for /api/v1/predict-admet response."""

    predictions: Dict[str, Any]
    summary: str

    def to_dict(self) -> Dict[str, Any]:
        """Convert response object to dictionary."""
        return asdict(self)

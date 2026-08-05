"""
Virtual Screening Response Schema dataclass.

Provides structured builders for /api/v1/screen-targets response payload.
"""

from dataclasses import asdict, dataclass
from typing import Any, Dict, List


@dataclass
class VirtualScreeningResponse:
    """Schema for /api/v1/screen-targets response."""

    compound: Dict[str, Any]
    total_targets_screened: int
    top_targets: List[Dict[str, Any]]
    summary: str

    def to_dict(self) -> Dict[str, Any]:
        """Convert response object to dictionary."""
        return asdict(self)

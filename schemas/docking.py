"""
Molecular Docking Response Schema dataclass.

Provides structured builders for /api/v1/dock-molecule response payload.
"""

from dataclasses import asdict, dataclass
from typing import Any, Dict


@dataclass
class DockingResponse:
    """Schema for /api/v1/dock-molecule response."""

    protein: Dict[str, Any]
    ligand: Dict[str, Any]
    docking: Dict[str, Any]
    interactions: Dict[str, Any]
    viewer: Dict[str, Any]
    summary: str

    def to_dict(self) -> Dict[str, Any]:
        """Convert response object to dictionary."""
        return asdict(self)

"""
Molecular Intelligence response schema.

Provides structured builders for /api/v1/molecular-intelligence endpoint responses.
"""

from dataclasses import asdict, dataclass, field
from typing import Any, Dict, List


@dataclass
class MolecularIntelligenceResponse:
    """Schema for /api/v1/molecular-intelligence response."""

    descriptors: Dict[str, Any]
    drug_likeness: Dict[str, Any]
    functional_groups: List[str] = field(default_factory=list)
    similar_compounds: List[Dict[str, Any]] = field(default_factory=list)
    ai_summary: str = ""

    def to_dict(self) -> Dict[str, Any]:
        """Convert response object to dictionary."""
        return asdict(self)

"""
Bioisostere Response Schema dataclasses.
"""

from dataclasses import asdict, dataclass
from typing import Any, Dict, List


@dataclass
class BioisostereResponse:
    """Schema for /api/v1/suggest-bioisosteres response."""

    query_smiles: str
    detected_groups: List[str]
    suggestions: List[Dict[str, Any]]
    ranked_suggestions: List[Dict[str, Any]]
    summary: str

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)

"""
SAR Response Schema dataclasses.
"""

from dataclasses import asdict, dataclass
from typing import Any, Dict, List


@dataclass
class SARAnalysisResponse:
    """Schema for /api/v1/analyze-sar response."""

    query_smiles: str
    reference_count: int
    similar_compounds: List[Dict[str, Any]]
    activity_cliffs: List[Dict[str, Any]]
    sar_trends: List[Dict[str, Any]]
    fg_contributions: List[Dict[str, Any]]
    steric_analysis: Dict[str, Any]
    electronic_analysis: Dict[str, Any]
    lipophilicity_trends: Dict[str, Any]
    optimization_vectors: List[str]
    summary: str

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class ScaffoldResponse:
    """Schema for /api/v1/scaffold/{compound} response."""

    query: str
    smiles: str
    murcko_scaffold: Dict[str, Any]
    generic_scaffold: str
    ring_systems: List[str]
    scaffold_frequency: int
    similar_scaffolds: List[Dict[str, Any]]
    decomposition: Dict[str, Any]

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)

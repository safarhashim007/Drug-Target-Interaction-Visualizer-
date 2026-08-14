"""
Compound-related response schemas.

Provides structured builders for compound lookup and analysis API responses,
ensuring consistent JSON shape across all endpoints.
"""

from dataclasses import asdict, dataclass, field
from typing import Any, Dict, List, Optional


@dataclass
class CompoundResponse:
    """Schema for /api/v1/compound response."""

    name: str
    smiles: str
    cid: Optional[int] = None
    formula: Optional[str] = None
    mw: Optional[float] = None
    logp: Optional[float] = None
    tpsa: Optional[float] = None
    hbd: Optional[int] = None
    hba: Optional[int] = None
    rot: Optional[int] = None

    def to_dict(self) -> Dict[str, Any]:
        """Convert response object to dictionary."""
        return asdict(self)


@dataclass
class TargetInteraction:
    """Schema for a single predicted target interaction."""

    name: str
    cls: str
    aff: float
    conf: str
    col: str
    desc: str = ""
    conf_desc: str = ""

    def to_dict(self) -> Dict[str, Any]:
        """Convert target interaction object to dictionary."""
        return asdict(self)


@dataclass
class AnalysisResponse:
    """Schema for /api/v1/analyze response."""

    name: str
    smiles: str
    mw: float
    logp: float
    hbd: int
    hba: int
    tpsa: float
    rot_bonds: int
    qed: float
    rings: int
    aromatic_rings: int
    fsp3: float
    complexity: float
    formula: str = ""
    descriptors: Dict[str, Any] = field(default_factory=dict)
    targets: List[Any] = field(default_factory=list)
    svg2d: str = ""
    mblock: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        """Convert analysis object to dictionary."""
        result = asdict(self)
        result["targets"] = [t if isinstance(t, dict) else asdict(t) for t in self.targets]
        return result

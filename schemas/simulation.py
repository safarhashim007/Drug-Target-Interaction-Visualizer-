"""
Schemas for Molecular Dynamics API endpoints.
"""

from dataclasses import dataclass, field
from typing import Any, Dict, List


@dataclass
class SimulateComplexRequestSchema:
    """Request schema for POST /api/v1/simulate-complex."""

    smiles: str
    target_symbol: str = "EGFR"
    simulation_time_ns: float = 10.0
    engine: str = "openmm"
    format: str = "json"


@dataclass
class TrajectorySummarySchema:
    """Trajectory summary statistics schema."""

    mean_rmsd: float
    max_rmsd: float
    mean_rg: float
    hbond_persistence: float
    mean_com_dist: float
    ligand_mobility_index: float
    secondary_structure_stability: float
    total_frames: int
    time_series: Dict[str, List[Any]] = field(default_factory=dict)


@dataclass
class EnergySummarySchema:
    """Thermodynamic energy analysis schema."""

    mean_potential_energy_kj: float
    mean_kinetic_energy_kj: float
    mean_total_energy_kj: float
    mean_temperature_k: float
    mean_pressure_bar: float
    mmgbsa: Dict[str, float] = field(default_factory=dict)


@dataclass
class StabilityResponseSchema:
    """Structural binding stability evaluation schema."""

    score: float
    confidence: float
    classification: str
    breakdown: Dict[str, float] = field(default_factory=dict)


@dataclass
class SimulateComplexResponseSchema:
    """Response schema for POST /api/v1/simulate-complex."""

    job_id: str
    simulation: Dict[str, Any]
    trajectory: TrajectorySummarySchema
    energies: EnergySummarySchema
    stability: StabilityResponseSchema
    summary: str

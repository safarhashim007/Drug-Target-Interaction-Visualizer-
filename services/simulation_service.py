"""
Molecular Dynamics Simulation Service Layer.

Orchestrates simulation execution, hybrid repository caching, telemetry metrics,
and multi-format export formatting (JSON, CSV, Simulation Report).
"""

from typing import Any, Dict, cast

from ai.molecular_dynamics import simulate_complex
from repository.cache_repository import global_cache
from utils.logger import get_logger, log_structured
from utils.metrics import (
    AVERAGE_RMSD_GAUGE,
    AVERAGE_SIMULATION_TIME_GAUGE,
    SIMULATION_LATENCY,
    TRAJECTORY_LATENCY,
)

logger = get_logger(__name__)


def run_complex_simulation(
    smiles: str,
    target_symbol: str = "EGFR",
    simulation_time_ns: float = 10.0,
    engine_type: str = "openmm",
) -> Dict[str, Any]:
    """
    Service entry point for molecular dynamics simulation with hybrid caching.

    Args:
        smiles: Validated SMILES representation.
        target_symbol: Protein target symbol.
        simulation_time_ns: Simulation duration (ns).
        engine_type: Simulation engine.

    Returns:
        Structured simulation response dictionary.
    """
    clean_smiles = smiles.strip()
    clean_target = target_symbol.strip().upper()
    cache_key = f"md_sim:{clean_smiles}:{clean_target}:{simulation_time_ns}:{engine_type}"

    cached = global_cache.get(cache_key)
    if cached is not None and isinstance(cached, dict):
        log_structured(
            logger,
            10,
            "Cache hit for molecular dynamics simulation",
            smiles=clean_smiles[:30],
            target=clean_target,
        )
        return cast(Dict[str, Any], cached)

    with SIMULATION_LATENCY.time():
        with TRAJECTORY_LATENCY.time():
            result = simulate_complex(
                smiles=clean_smiles,
                target_symbol=clean_target,
                simulation_time_ns=simulation_time_ns,
                engine_type=engine_type,
            )

    # Record Prometheus Gauges
    try:
        avg_rmsd = result["trajectory"]["mean_rmsd"]
        AVERAGE_RMSD_GAUGE.set(avg_rmsd)
        AVERAGE_SIMULATION_TIME_GAUGE.set(simulation_time_ns)
    except Exception as err:
        logger.warning("Could not record simulation metrics: %s", type(err).__name__)

    global_cache.set(cache_key, result, ttl=3600)
    return cast(Dict[str, Any], result)

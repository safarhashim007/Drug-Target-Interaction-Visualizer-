"""
Lead Optimization Service Layer.

Orchestrates SAR, lead optimization, bioisostere replacement, and scaffold analysis
with hybrid caching, Prometheus metric telemetry, and export handling.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, cast

from ai.bioisosteres import suggest_bioisosteres
from ai.lead_optimization import optimize_lead
from ai.optimization import OptimizationWeights
from ai.sar import analyze_sar
from ai.scaffold import analyze_scaffold
from repository.cache_repository import global_cache
from schemas.bioisostere import BioisostereResponse
from schemas.optimization import OptimizationResponse
from schemas.sar import SARAnalysisResponse, ScaffoldResponse
from utils.logger import get_logger, log_structured
from utils.metrics import (
    AVERAGE_OPTIMIZATION_SCORE,
    BIOISOSTERE_LATENCY,
    OPTIMIZATION_LATENCY,
    SAR_LATENCY,
)

logger = get_logger(__name__)


def run_sar_analysis(smiles: str, target_symbol: str = "EGFR") -> Dict[str, Any]:
    """
    Execute SAR analysis with hybrid repository caching.
    """
    clean_smiles = smiles.strip()
    clean_target = target_symbol.strip().upper()
    cache_key = f"sar:{clean_smiles}:{clean_target}"

    cached = global_cache.get(cache_key)
    if cached is not None and isinstance(cached, dict):
        log_structured(
            logger, 10, "Cache hit for SAR analysis", smiles=clean_smiles[:30], target=clean_target
        )
        return cast(Dict[str, Any], cached)

    with SAR_LATENCY.time():
        raw_result = analyze_sar(clean_smiles, target_symbol=clean_target)
        resp = SARAnalysisResponse(**raw_result).to_dict()

    global_cache.set(cache_key, resp, ttl=3600)
    return resp


def run_lead_optimization(
    smiles: str,
    target_symbol: str = "EGFR",
    weights_dict: Optional[Dict[str, float]] = None,
    top_n: int = 10,
) -> Dict[str, Any]:
    """
    Execute lead optimization with hybrid repository caching and Prometheus metrics.
    """
    clean_smiles = smiles.strip()
    clean_target = target_symbol.strip().upper()

    weights = None
    if weights_dict:
        try:
            weights = OptimizationWeights(**weights_dict)
        except Exception:
            weights = None

    weights_hash = hash(frozenset(weights_dict.items())) if weights_dict else "default"
    cache_key = f"lead_opt:{clean_smiles}:{clean_target}:{weights_hash}:{top_n}"

    cached = global_cache.get(cache_key)
    if cached is not None and isinstance(cached, dict):
        log_structured(
            logger,
            10,
            "Cache hit for lead optimization",
            smiles=clean_smiles[:30],
            target=clean_target,
        )
        return cast(Dict[str, Any], cached)

    with OPTIMIZATION_LATENCY.time():
        raw_result = optimize_lead(
            smiles=clean_smiles, target_symbol=clean_target, weights=weights, top_n=top_n
        )
        resp = OptimizationResponse(**raw_result).to_dict()

    # Gauge metric recording
    try:
        baseline_score = resp.get("baseline", {}).get("total_score", 0.0)
        AVERAGE_OPTIMIZATION_SCORE.set(baseline_score)
    except Exception as err:
        logger.warning("Could not record optimization metric: %s", type(err).__name__)

    global_cache.set(cache_key, resp, ttl=3600)
    return resp


def run_bioisostere_suggestions(
    smiles: str, target_groups: Optional[List[str]] = None
) -> Dict[str, Any]:
    """
    Execute bioisostere replacement suggestions with caching.
    """
    clean_smiles = smiles.strip()
    groups_key = "-".join(sorted(target_groups)) if target_groups else "all"
    cache_key = f"bioisostere:{clean_smiles}:{groups_key}"

    cached = global_cache.get(cache_key)
    if cached is not None and isinstance(cached, dict):
        log_structured(
            logger, 10, "Cache hit for bioisostere suggestions", smiles=clean_smiles[:30]
        )
        return cast(Dict[str, Any], cached)

    with BIOISOSTERE_LATENCY.time():
        raw_result = suggest_bioisosteres(clean_smiles, target_groups=target_groups)
        resp = BioisostereResponse(**raw_result).to_dict()

    global_cache.set(cache_key, resp, ttl=3600)
    return resp


def run_scaffold_analysis(query_or_smiles: str) -> Dict[str, Any]:
    """
    Execute scaffold analysis with caching.
    """
    clean_query = query_or_smiles.strip()
    cache_key = f"scaffold:{clean_query}"

    cached = global_cache.get(cache_key)
    if cached is not None and isinstance(cached, dict):
        log_structured(logger, 10, "Cache hit for scaffold analysis", query=clean_query[:30])
        return cast(Dict[str, Any], cached)

    raw_result = analyze_scaffold(clean_query)
    resp = ScaffoldResponse(**raw_result).to_dict()

    global_cache.set(cache_key, resp, ttl=3600)
    return resp

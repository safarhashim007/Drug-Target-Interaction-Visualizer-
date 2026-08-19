"""
Execution engine for the Counterfactual Target Specificity Engine (CTSE).

Runs standardized affinity prediction across requested, related, and unrelated targets,
enforcing methodology consistency and hybrid caching.
"""

from __future__ import annotations

import concurrent.futures
import math
import time
from typing import Any, Callable, Dict, List, Optional, Tuple

from ai.binding_affinity import predict_binding_affinity
from ai.target_database import TARGET_DATABASE, get_target_fasta, get_target_info
from intelligence.target_profiles import resolve_target_class
from repository.cache_repository import global_cache
from services.descriptor_service import parse_smiles
from specificity.background_panel import get_counterfactual_panel
from specificity.models import CTSEAnalysisResult, TargetEvaluation
from specificity.specificity import compute_msi
from utils.logger import get_logger, log_structured
from utils.profiler import profile_function

logger = get_logger(__name__)


def _evaluate_single_target(
    smiles: str,
    target_meta: Dict[str, str],
    is_requested: bool,
    is_related: bool,
    predictor_func: Optional[Callable[[str, str], Dict[str, Any]]] = None,
    use_cache: bool = True,
) -> TargetEvaluation:
    """Evaluate binding affinity for a single target in the panel."""
    symbol = target_meta["symbol"].upper()
    info = get_target_info(symbol) or target_meta
    fasta = get_target_fasta(symbol) or info.get("fasta", "")
    target_class = resolve_target_class(symbol, info).value
    family = info.get("family", target_class)

    predictor = predictor_func or predict_binding_affinity
    fasta_hash = abs(hash(fasta)) if fasta else abs(hash(symbol))
    cache_key = f"ctse:{smiles}:{symbol}:{fasta_hash}"

    pred_res = None
    if use_cache:
        cached = global_cache.get(cache_key)
        if cached is not None and isinstance(cached, dict):
            pred_res = cached

    if pred_res is None:
        try:
            pred_res = predictor(smiles, fasta)
            if use_cache:
                global_cache.set(cache_key, pred_res, ttl=600)
        except Exception as e:
            logger.warning(f"Affinity evaluation failed for target {symbol}: {e}")
            pred_res = {
                "prediction": {
                    "affinity_score": 5.0,
                    "binding_probability": 0.50,
                    "classification": "Inferred",
                    "confidence": 0.50,
                }
            }

    pred_payload = pred_res.get("prediction", pred_res)
    score = float(pred_payload.get("affinity_score", 5.0))
    prob = float(pred_payload.get("binding_probability", 0.50))
    classification = str(pred_payload.get("classification", "Moderate Binder"))

    return TargetEvaluation(
        symbol=symbol,
        name=info.get("name", symbol),
        family=family,
        target_class=target_class,
        affinity_score=round(score, 2),
        binding_probability=round(prob, 2),
        classification=classification,
        is_requested=is_requested,
        is_related=is_related,
        uniprot_id=info.get("uniprot_id"),
    )


@profile_function(operation="evaluate_ctse")
def evaluate_ctse(
    smiles: str,
    requested_target: str = "EGFR",
    compound_name: Optional[str] = None,
    max_related: int = 4,
    max_unrelated: int = 6,
    predictor_func: Optional[Callable[[str, str], Dict[str, Any]]] = None,
    use_cache: bool = True,
    parallel: bool = True,
    requested_affinity_override: Optional[float] = None,
) -> CTSEAnalysisResult:
    """
    Run full Counterfactual Target Specificity analysis.

    Args:
        smiles: Validated SMILES representation of compound.
        requested_target: Gene symbol of candidate's target (e.g. 'EGFR').
        compound_name: Optional name for reporting.
        max_related: Max related counterfactual targets.
        max_unrelated: Max unrelated background control targets.
        predictor_func: Optional affinity predictor override.
        use_cache: Enable/disable hybrid cache.
        parallel: Enable/disable thread pool execution.
        requested_affinity_override: Optional override for requested target's pKd.

    Returns:
        CTSEAnalysisResult object with complete MSI analysis and background distributions.
    """
    t0 = time.time()
    clean_smiles = smiles.strip()
    target_clean = (requested_target or "EGFR").strip().upper()

    # 1. Select panel targets
    target_class_name, related_meta_list, unrelated_meta_list = get_counterfactual_panel(
        requested_target_symbol=target_clean,
        max_related=max_related,
        max_unrelated=max_unrelated,
    )

    requested_meta = get_target_info(target_clean) or {
        "symbol": target_clean,
        "name": target_clean,
        "family": target_class_name,
    }

    # 2. Evaluate all targets in panel
    all_eval_tasks: List[Tuple[Dict[str, str], bool, bool]] = [
        (requested_meta, True, False),
    ]
    for r in related_meta_list:
        all_eval_tasks.append((r, False, True))
    for u in unrelated_meta_list:
        all_eval_tasks.append((u, False, False))

    eval_results: List[TargetEvaluation] = []

    if parallel and len(all_eval_tasks) > 1:
        max_workers = min(12, len(all_eval_tasks))
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as executor:
            future_to_task = {
                executor.submit(
                    _evaluate_single_target,
                    clean_smiles,
                    meta,
                    is_req,
                    is_rel,
                    predictor_func,
                    use_cache,
                ): (meta, is_req, is_rel)
                for meta, is_req, is_rel in all_eval_tasks
            }
            for future in concurrent.futures.as_completed(future_to_task):
                try:
                    eval_results.append(future.result())
                except Exception as e:
                    logger.error(f"Error evaluating target in CTSE panel: {e}")
    else:
        for meta, is_req, is_rel in all_eval_tasks:
            eval_results.append(
                _evaluate_single_target(
                    clean_smiles, meta, is_req, is_rel, predictor_func, use_cache
                )
            )

    # 3. Partition results
    requested_eval = next((e for e in eval_results if e.is_requested), None)
    if requested_eval is None:
        # Fallback evaluation if missing
        requested_eval = _evaluate_single_target(
            clean_smiles, requested_meta, True, False, predictor_func, use_cache
        )

    # Apply override if specified
    if requested_affinity_override is not None:
        override_score = round(float(requested_affinity_override), 2)
        override_prob = round(min(0.99, max(0.01, 1.0 / (1.0 + math.exp(-(override_score - 6.0))))), 2) if hasattr(math, "exp") else 0.85
        requested_eval = TargetEvaluation(
            symbol=requested_eval.symbol,
            name=requested_eval.name,
            family=requested_eval.family,
            target_class=requested_eval.target_class,
            affinity_score=override_score,
            binding_probability=override_prob,
            classification=requested_eval.classification,
            is_requested=True,
            is_related=False,
            uniprot_id=requested_eval.uniprot_id,
        )

    related_evals = [e for e in eval_results if e.is_related and not e.is_requested]
    unrelated_evals = [e for e in eval_results if not e.is_related and not e.is_requested]

    # Sort each group deterministically by symbol
    related_evals.sort(key=lambda x: x.symbol)
    unrelated_evals.sort(key=lambda x: x.symbol)

    # 4. Compute MSI
    msi_result = compute_msi(
        requested_eval=requested_eval,
        related_evals=related_evals,
        unrelated_evals=unrelated_evals,
    )

    elapsed = round(time.time() - t0, 3)
    log_structured(
        logger,
        20,
        "CTSE analysis complete",
        compound=compound_name or clean_smiles[:15],
        target=target_clean,
        msi_score=msi_result.msi_score,
        classification=msi_result.classification.value,
        elapsed_sec=elapsed,
    )

    return CTSEAnalysisResult(
        compound_smiles=clean_smiles,
        compound_name=compound_name,
        requested_target=target_clean,
        target_evaluation=requested_eval,
        related_evaluations=related_evals,
        unrelated_evaluations=unrelated_evals,
        msi=msi_result,
    )

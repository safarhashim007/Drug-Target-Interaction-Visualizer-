"""
Multi-Target Virtual Screening & Polypharmacology Profiling Engine.

Screens a small-molecule drug candidate against an entire panel of biological targets (50+ curated proteins)
in parallel using thread pool execution, per-target caching, and automated polypharmacology ranking.
"""

import concurrent.futures
import time
from typing import Any, Dict, List, Optional

from ai.binding_affinity import predict_binding_affinity
from ai.target_database import TARGET_DATABASE, list_known_targets
from repository.cache_repository import global_cache
from services.descriptor_service import calculate_descriptors, parse_smiles
from utils.logger import get_logger, log_structured
from utils.metrics import SCREENING_LATENCY, TARGETS_SCREENED_COUNTER
from utils.profiler import profile_function

logger = get_logger(__name__)


@profile_function(operation="screen_compound")
def screen_compound(
    smiles: str, top_n: int = 10, target_symbols: Optional[List[str]] = None
) -> Dict[str, Any]:
    """
    Screen a SMILES drug candidate against the target protein database panel.

    Args:
        smiles: Validated SMILES representation of the small molecule.
        top_n: Number of top-ranked target binding hits to return (default 10).
        target_symbols: Optional explicit list of target symbols to screen.

    Returns:
        Dict containing compound info, total_targets_screened, top_targets, and summary.
    """
    t0 = time.time()

    # 1. Parse & validate molecule
    mol = parse_smiles(smiles)
    descriptors = calculate_descriptors(mol)

    compound_info = {
        "smiles": smiles,
        "mw": descriptors["mw"],
        "logp": descriptors["logp"],
        "hbd": descriptors["hbd"],
        "hba": descriptors["hba"],
        "tpsa": descriptors["tpsa"],
    }

    # 2. Select Targets to Screen
    all_targets = list_known_targets()
    if target_symbols:
        allowed = {s.strip().upper() for s in target_symbols}
        targets_to_screen = [t for t in all_targets if t["symbol"].upper() in allowed]
    else:
        targets_to_screen = all_targets

    if not targets_to_screen:
        targets_to_screen = all_targets

    total_count = len(targets_to_screen)

    # 3. Parallel Prediction Pipeline
    results_list: List[Dict[str, Any]] = []

    def _screen_single_target(t_meta: Dict[str, str]) -> Dict[str, Any]:
        symbol = t_meta["symbol"]
        fasta = TARGET_DATABASE.get(symbol, {}).get("fasta", "")
        fasta_hash = abs(hash(fasta))
        cache_key = f"affinity:{smiles}:{fasta_hash}"

        cached = global_cache.get(cache_key)
        if cached is not None and isinstance(cached, dict):
            pred_data = cached
        else:
            pred_data = predict_binding_affinity(smiles, fasta)
            global_cache.set(cache_key, pred_data)

        p = pred_data["prediction"]
        return {
            "symbol": symbol,
            "full_name": t_meta["name"],
            "uniprot_id": t_meta["uniprot_id"],
            "family": t_meta["family"],
            "disease": t_meta["disease"],
            "probability": p["binding_probability"],
            "affinity": p["affinity_score"],
            "classification": p["classification"],
            "confidence": p["confidence"],
        }

    max_workers = min(16, max(1, total_count))
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as executor:
        future_map = {
            executor.submit(_screen_single_target, target): target for target in targets_to_screen
        }
        for future in concurrent.futures.as_completed(future_map):
            try:
                res = future.result()
                results_list.append(res)
            except Exception as e:
                t_meta = future_map[future]
                logger.warning(f"Screening failed for target {t_meta['symbol']}: {e}")

    # 4. Telemetry tracking
    elapsed = time.time() - t0
    TARGETS_SCREENED_COUNTER.inc(total_count)
    SCREENING_LATENCY.observe(elapsed)

    # 5. Sort & Rank Targets
    # Primary sort: binding probability (descending), secondary: affinity score (descending)
    sorted_targets = sorted(
        results_list,
        key=lambda x: (x["probability"], x["affinity"], x["confidence"]),
        reverse=True,
    )

    top_targets = sorted_targets[:top_n]

    # 6. Generate Deterministic Polypharmacology Summary
    summary = generate_polypharmacology_summary(compound_info, top_targets, total_count)

    result: Dict[str, Any] = {
        "compound": compound_info,
        "total_targets_screened": total_count,
        "top_targets": top_targets,
        "summary": summary,
    }

    log_structured(
        logger,
        20,
        "Multi-target virtual screening complete",
        screened_count=total_count,
        top_target=top_targets[0]["symbol"] if top_targets else None,
        top_affinity=top_targets[0]["affinity"] if top_targets else None,
        duration_sec=round(elapsed, 3),
    )
    return result


@profile_function(operation="generate_polypharmacology_summary")
def generate_polypharmacology_summary(
    compound_info: Dict[str, Any], top_targets: List[Dict[str, Any]], total_screened: int
) -> str:
    """
    Generate deterministic evidence-based polypharmacology and off-target biological interpretation.

    Args:
        compound_info: Molecule property dictionary.
        top_targets: Ranked top target predictions.
        total_screened: Total number of targets evaluated.

    Returns:
        Formatted scientific summary text.
    """
    if not top_targets:
        return f"Screened compound against {total_screened} target proteins. No strong binding interactions identified."

    sentences: List[str] = []
    primary = top_targets[0]
    strong_binders = [t for t in top_targets if t["classification"] == "Strong Binder"]
    moderate_binders = [t for t in top_targets if t["classification"] == "Moderate Binder"]

    # 1. Primary Target Statement
    sentences.append(
        f"Virtual screening across a panel of {total_screened} human target proteins identifies {primary['symbol']} "
        f"({primary['full_name']}) as the primary predicted biological target "
        f"(affinity: {primary['affinity']} pKd, {int(round(primary['probability'] * 100))}% binding probability)."
    )

    # 2. Polypharmacology & Secondary Target Profile
    if len(strong_binders) > 1:
        other_strong = [t["symbol"] for t in strong_binders[1:4]]
        sentences.append(
            f"The molecule exhibits multi-target polypharmacology, demonstrating strong predicted affinity for additional targets: {', '.join(other_strong)}."
        )
    elif moderate_binders:
        other_mod = [t["symbol"] for t in moderate_binders[:3]]
        sentences.append(
            f"Secondary predicted binding hits with moderate affinity include: {', '.join(other_mod)}."
        )

    # 3. Protein Family Diversity & Off-Target Selectivity Window
    families = list({t["family"] for t in top_targets[:5]})
    if len(families) == 1:
        sentences.append(
            f"Binding interactions are selectively concentrated within the {families[0]} protein family, indicating high target selectivity."
        )
    elif len(families) > 1:
        sentences.append(
            f"Cross-family binding potential spans {', '.join(families[:3])}, suggesting off-target signaling pathways to evaluate during optimization."
        )

    return " ".join(sentences)

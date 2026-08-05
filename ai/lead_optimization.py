"""
Lead Optimization Engine Orchestrator.

Combines SAR analysis, MMPA candidate generation, scaffold decomposition,
bioisostere suggestions, and multi-objective optimization into a unified workflow.
"""

from __future__ import annotations

import time
from typing import Any, Dict, Optional

from ai.druglikeness import evaluate_drug_likeness
from ai.inference import predict_admet
from ai.matched_pairs import analyze_matched_pairs
from ai.optimization import MultiObjectiveOptimizer, OptimizationWeights
from ai.physchem_optimizer import generate_medchem_recommendations
from ai.sar import analyze_sar
from ai.scaffold import analyze_scaffold
from services.descriptor_service import calculate_descriptors, parse_smiles
from utils.logger import get_logger, log_structured
from utils.metrics import OPTIMIZATION_LATENCY
from utils.profiler import profile_function

logger = get_logger(__name__)


@profile_function(operation="optimize_lead")
def optimize_lead(
    smiles: str,
    target_symbol: str = "EGFR",
    weights: Optional[OptimizationWeights] = None,
    top_n: int = 10,
) -> Dict[str, Any]:
    """
    Execute end-to-end lead optimization analysis.

    1. Score baseline molecule
    2. Apply MMP transformations to generate candidates
    3. Perform multi-objective scoring and Pareto analysis
    4. Integrate SAR analysis, scaffold breakdown, and MedChem recommendations
    """
    t0 = time.time()
    optimizer = MultiObjectiveOptimizer(weights=weights)

    # 1. Baseline Evaluation
    mol = parse_smiles(smiles)
    desc = calculate_descriptors(mol)
    d_like = evaluate_drug_likeness(mol)
    admet_res = predict_admet(smiles)
    admet = admet_res.get("predictions", {})

    # Baseline components
    base_components = {
        "binding_affinity": 0.72,  # Baseline affinity
        "admet_score": 0.75 if admet.get("solubility", {}).get("logs", -3.0) >= -4.0 else 0.45,
        "stability_score": 0.70,
        "drug_likeness": d_like["qed"],
        "synthetic_accessibility": 0.80,
        "toxicity_score": 0.85 if admet.get("ames", {}).get("prediction") == "Non-toxic" else 0.40,
        "lipinski_compliance": 1.0 if d_like["lipinski"]["passes"] else 0.5,
    }

    baseline_score_obj = optimizer.score_candidate(
        smiles=smiles,
        transformation_name="Baseline Compound",
        components=base_components,
    )
    baseline_score = baseline_score_obj.total_score

    # 2. MMP Candidate Generation
    mmp_pairs = analyze_matched_pairs(smiles)
    candidates = []

    for _idx, pair in enumerate(mmp_pairs, start=1):

        mod_smiles = pair["modified_smiles"]
        deltas = pair["property_delta"]

        # Delta estimate logic for candidate scoring
        cand_b_aff = max(
            0.0,
            min(
                1.0, base_components["binding_affinity"] + (pair["estimated_activity_delta"] * 0.05)
            ),
        )
        cand_logp = desc["logp"] + deltas.get("logp", 0.0)
        cand_admet = 0.80 if 1.5 <= cand_logp <= 4.0 else 0.50

        cand_components = {
            "binding_affinity": cand_b_aff,
            "admet_score": cand_admet,
            "stability_score": base_components["stability_score"],
            "drug_likeness": min(1.0, base_components["drug_likeness"] + 0.05),
            "synthetic_accessibility": 0.75,
            "toxicity_score": base_components["toxicity_score"],
            "lipinski_compliance": 1.0 if desc["mw"] + deltas.get("mw", 0.0) <= 500 else 0.5,
        }

        c_obj = optimizer.score_candidate(
            smiles=mod_smiles,
            transformation_name=pair["transformation_name"],
            components=cand_components,
            baseline_score=baseline_score,
        )
        candidates.append(c_obj)

    # Pareto filtering
    candidates = optimizer.compute_pareto_frontier(candidates)
    candidates.sort(key=lambda c: c.total_score, reverse=True)

    # Add ranks
    ranked_candidates = []
    for idx, c in enumerate(candidates[:top_n], start=1):
        c.rank = idx
        ranked_candidates.append(c.__dict__)

    # 3. Supplemental Analyses
    sar_res = analyze_sar(smiles, target_symbol=target_symbol)
    scaff_res = analyze_scaffold(smiles)
    recs = generate_medchem_recommendations(smiles)

    elapsed = time.time() - t0
    OPTIMIZATION_LATENCY.observe(elapsed)

    summary_text = (
        f"Lead optimization completed for query compound against target {target_symbol}. "
        f"Generated {len(mmp_pairs)} candidates via MMP transformations; top candidate "
        f"achieved optimization score {candidates[0].total_score:.2f} (Δ {candidates[0].delta_score:+.2f})."
        if candidates
        else f"Lead optimization completed for query compound against target {target_symbol}."
    )

    log_structured(
        logger,
        20,
        "Lead optimization complete",
        target=target_symbol,
        candidate_count=len(ranked_candidates),
    )

    return {
        "baseline": baseline_score_obj.__dict__,
        "candidates": ranked_candidates,
        "recommendations": recs,
        "sar_analysis": sar_res,
        "scaffold": scaff_res,
        "summary": summary_text,
    }

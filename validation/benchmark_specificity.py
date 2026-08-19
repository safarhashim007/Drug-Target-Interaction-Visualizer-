"""
Scientific Benchmark and Validation Suite for CTSE and MSI.

Evaluates discrimination performance across Known Actives, Known Decoys/Inactives,
and Family Polypharmacological leads.
"""

from __future__ import annotations

import json
import time
from typing import Any, Dict, List
import numpy as np  # type: ignore

from specificity.counterfactuals import evaluate_ctse
from specificity.models import SpecificityClassification


BENCHMARK_CASES = [
    # ── 1. Known Actives (High target affinity + expected preference) ──────────
    {
        "compound_name": "Gefitinib",
        "smiles": "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
        "target": "EGFR",
        "expected_category": "ACTIVE",
        "expected_specificity": "TARGET_PREFERRED",
    },
    {
        "compound_name": "Lapatinib",
        "smiles": "CS(=O)(=O)CCNCc1ccc(-c2ccc3ncnc(Nc4ccc(OCc5cccc(F)c5)c(Cl)c4)c3c2)o1",
        "target": "EGFR",
        "expected_category": "ACTIVE_POLYPHARMACOLOGY",
        "expected_specificity": "FAMILY_SELECTIVE",
    },
    {
        "compound_name": "Imatinib",
        "smiles": "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
        "target": "ABL1",
        "expected_category": "ACTIVE",
        "expected_specificity": "TARGET_PREFERRED",
    },
    {
        "compound_name": "Celecoxib",
        "smiles": "Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1",
        "target": "COX2",
        "expected_category": "ACTIVE",
        "expected_specificity": "TARGET_PREFERRED",
    },
    {
        "compound_name": "Haloperidol",
        "smiles": "OC1(CCN(CCCC(=O)c2ccc(F)cc2)CC1)c1ccc(Cl)cc1",
        "target": "DRD2",
        "expected_category": "ACTIVE",
        "expected_specificity": "TARGET_PREFERRED",
    },
    # ── 2. True Decoys / Inactive Non-Binders against EGFR ─────────────────────
    {
        "compound_name": "Acetaminophen",
        "smiles": "CC(=O)Nc1ccc(O)cc1",
        "target": "EGFR",
        "expected_category": "DECOY",
        "expected_specificity": "NON_SPECIFIC",
    },
    {
        "compound_name": "Caffeine",
        "smiles": "Cn1c(=O)c2c(ncn2C)n(C)c1=O",
        "target": "EGFR",
        "expected_category": "DECOY",
        "expected_specificity": "NON_SPECIFIC",
    },
    {
        "compound_name": "Aspirin",
        "smiles": "CC(=O)Oc1ccccc1C(=O)O",
        "target": "EGFR",
        "expected_category": "DECOY",
        "expected_specificity": "NON_SPECIFIC",
    },
    {
        "compound_name": "Atenolol",
        "smiles": "CC(C)NCC(O)COc1ccc(CC(N)=O)cc1",
        "target": "EGFR",
        "expected_category": "DECOY",
        "expected_specificity": "NON_SPECIFIC",
    },
]


def run_ctse_benchmark() -> Dict[str, Any]:
    """Execute benchmark across all benchmark pairs."""
    print("=" * 80)
    print("MOLEVIA CTSE / MSI SCIENTIFIC VALIDATION BENCHMARK")
    print("=" * 80)

    results: List[Dict[str, Any]] = []
    active_msi_scores: List[float] = []
    decoy_msi_scores: List[float] = []

    for case in BENCHMARK_CASES:
        name = case["compound_name"]
        smiles = case["smiles"]
        target = case["target"]
        category = case["expected_category"]

        t0 = time.time()
        ctse_res = evaluate_ctse(
            smiles=smiles,
            requested_target=target,
            compound_name=name,
            use_cache=False,
            parallel=True,
        )
        elapsed = time.time() - t0

        msi = ctse_res.msi
        target_score = msi.target_score
        unrelated_median = msi.unrelated_distribution.median
        margin = msi.specificity_margin_vs_unrelated_median
        z_unrelated = msi.z_specificity_unrelated
        msi_score = msi.msi_score
        classification = msi.classification.value

        is_active = "ACTIVE" in category
        if is_active:
            active_msi_scores.append(msi_score)
        else:
            decoy_msi_scores.append(msi_score)

        record = {
            "compound": name,
            "target": target,
            "category": category,
            "target_score": target_score,
            "unrelated_median": unrelated_median,
            "margin": margin,
            "z_unrelated": z_unrelated,
            "msi_score": msi_score,
            "classification": classification,
            "is_family_selective": msi.is_family_selective,
            "is_promiscuous": msi.is_promiscuous,
            "elapsed_sec": round(elapsed, 3),
        }
        results.append(record)

        print(
            f"{name:<15} -> {target:<6} | Cat: {category:<20} | Target: {target_score:>4.2f} | "
            f"BG Med: {unrelated_median:>4.2f} | Margin: {margin:>+5.2f} | Z: {z_unrelated:>+4.2f} | "
            f"MSI: {msi_score:>5.1f} | Class: {classification}"
        )

    # Summary Statistics
    active_mean = float(np.mean(active_msi_scores))
    decoy_mean = float(np.mean(decoy_msi_scores))
    delta_msi = active_mean - decoy_mean

    print("-" * 80)
    print(f"Active Compounds Mean MSI : {active_mean:.2f} / 100")
    print(f"Decoy Inactives Mean MSI  : {decoy_mean:.2f} / 100")
    print(f"MSI Discrimination Delta  : +{delta_msi:.2f} points separation")
    print("=" * 80)

    summary = {
        "results": results,
        "active_mean_msi": active_mean,
        "decoy_mean_msi": decoy_mean,
        "discrimination_delta": delta_msi,
        "active_count": len(active_msi_scores),
        "decoy_count": len(decoy_msi_scores),
    }
    return summary


if __name__ == "__main__":
    run_ctse_benchmark()

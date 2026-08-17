"""
Comprehensive Evaluation & Benchmarking Runner for MIIS-1.0.

Computes statistical ranking metrics, classification discrimination, enrichment factors,
baseline comparisons, component ablation analysis, and confidence calibration.
Outputs structured summary CSVs to validation/results/.
"""

import csv
import json
import logging
import math
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

BASE_DIR = Path(__file__).resolve().parent.parent
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))

from validation.metrics import (
    compute_bootstrap_ci,
    compute_classification_metrics,
    compute_enrichment_factor,
    compute_pearson_correlation,
    compute_spearman_correlation,
)

# Configure logger
logger = logging.getLogger("validation.evaluate")
if not logger.handlers:
    handler = logging.StreamHandler()
    formatter = logging.Formatter("[%(asctime)s] [%(levelname)s] %(name)s: %(message)s")
    handler.setFormatter(formatter)
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)

RESULTS_DIR = BASE_DIR / "validation" / "results"
PREDICTIONS_CSV = RESULTS_DIR / "predictions.csv"
BASELINES_CSV = RESULTS_DIR / "baselines.csv"
ABLATION_CSV = RESULTS_DIR / "ablation.csv"
CONFIDENCE_CSV = RESULTS_DIR / "confidence_analysis.csv"
SUMMARY_JSON = RESULTS_DIR / "evaluation_summary.json"


def load_predictions(path: Path = PREDICTIONS_CSV) -> List[Dict[str, Any]]:
    """Load computed prediction records from CSV."""
    if not os.path.exists(path):
        raise FileNotFoundError(f"Predictions CSV not found: {path}. Run validation/run_benchmark.py first.")

    with open(path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        records = []
        for r in reader:
            parsed = {
                "compound_id": r["compound_id"],
                "compound_name": r["compound_name"],
                "smiles": r["smiles"],
                "target_symbol": r["target_symbol"],
                "experimental_affinity": float(r["experimental_affinity"]),
                "bioactivity_class": r["bioactivity_class"],
                "predicted_pkd": float(r["predicted_pkd"]) if r["predicted_pkd"] else None,
                "affinity_norm_score": float(r["affinity_norm_score"]),
                "docking_norm_score": float(r["docking_norm_score"]),
                "admet_norm_score": float(r["admet_norm_score"]),
                "druglikeness_norm_score": float(r["druglikeness_norm_score"]),
                "target_confidence_norm_score": float(r["target_confidence_norm_score"]),
                "total_penalties": float(r["total_penalties"]),
                "miis_raw_score": float(r["miis_raw_score"]),
                "miis_score": float(r["miis_score"]),
                "miis_confidence": float(r["miis_confidence"]),
                "priority": r["priority"],
            }
            records.append(parsed)
    return records


def evaluate_baselines(records: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """
    Compare MIIS-1.0 against individual components and simple arithmetic mean baseline.
    """
    y_exp = [r["experimental_affinity"] for r in records]

    # Define Candidate Methods
    methods = {
        "Affinity Only": [r["affinity_norm_score"] for r in records],
        "Docking Only": [r["docking_norm_score"] for r in records],
        "ADMET Only": [r["admet_norm_score"] for r in records],
        "Drug-likeness Only": [r["druglikeness_norm_score"] for r in records],
        "Simple Unweighted Mean": [
            (
                r["affinity_norm_score"]
                + r["docking_norm_score"]
                + r["admet_norm_score"]
                + r["druglikeness_norm_score"]
                + r["target_confidence_norm_score"]
            )
            / 5.0
            for r in records
        ],
        "MIIS-1.0 (Full Layer)": [r["miis_score"] for r in records],
    }

    baseline_rows = []

    for name, scores in methods.items():
        spearman_pt, spearman_lo, spearman_hi = compute_bootstrap_ci(
            scores, y_exp, lambda s, y: compute_spearman_correlation(s, y)[0]
        )
        pearson_pt, pearson_lo, pearson_hi = compute_bootstrap_ci(
            scores, y_exp, lambda s, y: compute_pearson_correlation(s, y)[0]
        )
        ef10_pt, ef10_lo, ef10_hi = compute_bootstrap_ci(
            scores, y_exp, lambda s, y: compute_enrichment_factor(s, y, fraction=0.10)
        )
        ef20_pt, ef20_lo, ef20_hi = compute_bootstrap_ci(
            scores, y_exp, lambda s, y: compute_enrichment_factor(s, y, fraction=0.20)
        )
        clf = compute_classification_metrics(scores, y_exp, active_threshold=7.0)

        baseline_rows.append(
            {
                "Method": name,
                "Spearman_rho": spearman_pt,
                "Spearman_95CI": f"[{spearman_lo}, {spearman_hi}]",
                "Pearson_r": pearson_pt,
                "Pearson_95CI": f"[{pearson_lo}, {pearson_hi}]",
                "EF@10%": ef10_pt,
                "EF@20%": ef20_pt,
                "ROC_AUC": clf["roc_auc"],
                "PR_AUC": clf["pr_auc"],
                "F1_Score": clf["f1"],
            }
        )

    return baseline_rows


def evaluate_ablation(records: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """
    Evaluate MIIS performance when omitting individual components (re-weighting remaining).
    """
    y_exp = [r["experimental_affinity"] for r in records]

    # Full weights: Aff 0.30, Dock 0.25, ADMET 0.20, DL 0.15, Tgt 0.10
    ablation_variants = {
        "MIIS-1.0 (Full)": [r["miis_score"] for r in records],
        "MIIS w/o Affinity": [
            max(
                0.0,
                min(
                    100.0,
                    (
                        0.357 * r["docking_norm_score"]
                        + 0.286 * r["admet_norm_score"]
                        + 0.214 * r["druglikeness_norm_score"]
                        + 0.143 * r["target_confidence_norm_score"]
                    )
                    - r["total_penalties"],
                ),
            )
            for r in records
        ],
        "MIIS w/o Docking": [
            max(
                0.0,
                min(
                    100.0,
                    (
                        0.40 * r["affinity_norm_score"]
                        + 0.267 * r["admet_norm_score"]
                        + 0.20 * r["druglikeness_norm_score"]
                        + 0.133 * r["target_confidence_norm_score"]
                    )
                    - r["total_penalties"],
                ),
            )
            for r in records
        ],
        "MIIS w/o ADMET": [
            max(
                0.0,
                min(
                    100.0,
                    (
                        0.375 * r["affinity_norm_score"]
                        + 0.3125 * r["docking_norm_score"]
                        + 0.1875 * r["druglikeness_norm_score"]
                        + 0.125 * r["target_confidence_norm_score"]
                    )
                    - r["total_penalties"],
                ),
            )
            for r in records
        ],
        "MIIS w/o Drug-likeness": [
            max(
                0.0,
                min(
                    100.0,
                    (
                        0.353 * r["affinity_norm_score"]
                        + 0.294 * r["docking_norm_score"]
                        + 0.235 * r["admet_norm_score"]
                        + 0.118 * r["target_confidence_norm_score"]
                    )
                    - r["total_penalties"],
                ),
            )
            for r in records
        ],
        "MIIS w/o Target Confidence": [
            max(
                0.0,
                min(
                    100.0,
                    (
                        0.333 * r["affinity_norm_score"]
                        + 0.278 * r["docking_norm_score"]
                        + 0.222 * r["admet_norm_score"]
                        + 0.167 * r["druglikeness_norm_score"]
                    )
                    - r["total_penalties"],
                ),
            )
            for r in records
        ],
    }

    ablation_rows = []
    for name, scores in ablation_variants.items():
        spearman_pt, spearman_lo, spearman_hi = compute_bootstrap_ci(
            scores, y_exp, lambda s, y: compute_spearman_correlation(s, y)[0]
        )
        pearson_pt, pearson_lo, pearson_hi = compute_bootstrap_ci(
            scores, y_exp, lambda s, y: compute_pearson_correlation(s, y)[0]
        )
        ef10 = compute_enrichment_factor(scores, y_exp, fraction=0.10)
        clf = compute_classification_metrics(scores, y_exp, active_threshold=7.0)

        ablation_rows.append(
            {
                "Ablation_Variant": name,
                "Spearman_rho": spearman_pt,
                "Spearman_95CI": f"[{spearman_lo}, {spearman_hi}]",
                "Pearson_r": pearson_pt,
                "Pearson_95CI": f"[{pearson_lo}, {pearson_hi}]",
                "EF@10%": ef10,
                "ROC_AUC": clf["roc_auc"],
                "PR_AUC": clf["pr_auc"],
                "F1_Score": clf["f1"],
            }
        )
    return ablation_rows


def evaluate_confidence_bins(records: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """
    Stratify predictions into confidence tiers and analyze error calibration.
    """
    bins = [
        ("0.50–0.59", 0.50, 0.5999),
        ("0.60–0.69", 0.60, 0.6999),
        ("0.70–0.79", 0.70, 0.7999),
        ("0.80–0.89", 0.80, 0.8999),
        ("0.90–1.00", 0.90, 1.0001),
    ]

    conf_rows = []

    for label, lo, hi in bins:
        in_bin = [r for r in records if lo <= r["miis_confidence"] <= hi]
        count = len(in_bin)

        if count > 0:
            scores = [r["miis_score"] for r in in_bin]
            y_exp = [r["experimental_affinity"] for r in in_bin]
            # Convert experimental pAffinity to 0-100 scale for MAE calculation
            # pAffinity 4.0 -> 0, 10.0 -> 100
            y_exp_scaled = [max(0.0, min(100.0, ((y - 4.0) / 6.0) * 100.0)) for y in y_exp]
            mae = float(np.mean([abs(s - exp) for s, exp in zip(scores, y_exp_scaled)]))

            # Active hit rate
            actives = sum(1 for y in y_exp if y >= 7.0)
            hit_rate = round((actives / count) * 100.0, 1)

            if count >= 3:
                rho, _ = compute_spearman_correlation(scores, y_exp)
            else:
                rho = None
        else:
            mae = None
            hit_rate = None
            rho = None

        conf_rows.append(
            {
                "Confidence_Bin": label,
                "Compound_Count": count,
                "Active_Hit_Rate_%": hit_rate,
                "Mean_Absolute_Error_Pts": round(mae, 2) if mae is not None else None,
                "Spearman_rho": rho,
            }
        )

    return conf_rows


def run_evaluation() -> Dict[str, Any]:
    """Execute complete validation suite and generate output CSVs and JSON."""
    logger.info("Executing comprehensive MIIS-1.0 statistical evaluation...")
    records = load_predictions(PREDICTIONS_CSV)
    logger.info(f"Loaded {len(records)} prediction records.")

    y_exp = [r["experimental_affinity"] for r in records]
    miis_scores = [r["miis_score"] for r in records]

    # 1. Overall MIIS Core Metrics
    spearman_pt, sp_lo, sp_hi = compute_bootstrap_ci(
        miis_scores, y_exp, lambda s, y: compute_spearman_correlation(s, y)[0]
    )
    pearson_pt, pe_lo, pe_hi = compute_bootstrap_ci(
        miis_scores, y_exp, lambda s, y: compute_pearson_correlation(s, y)[0]
    )
    ef01 = compute_enrichment_factor(miis_scores, y_exp, fraction=0.01)
    ef05 = compute_enrichment_factor(miis_scores, y_exp, fraction=0.05)
    ef10 = compute_enrichment_factor(miis_scores, y_exp, fraction=0.10)
    ef20 = compute_enrichment_factor(miis_scores, y_exp, fraction=0.20)
    clf_metrics = compute_classification_metrics(miis_scores, y_exp, active_threshold=7.0)

    overall_metrics = {
        "dataset_size": len(records),
        "active_count": sum(1 for y in y_exp if y >= 7.0),
        "moderate_count": sum(1 for y in y_exp if 5.0 <= y < 7.0),
        "inactive_count": sum(1 for y in y_exp if y < 5.0),
        "spearman_rho": spearman_pt,
        "spearman_95ci": [sp_lo, sp_hi],
        "pearson_r": pearson_pt,
        "pearson_95ci": [pe_lo, pe_hi],
        "enrichment_factors": {
            "EF_1%": ef01,
            "EF_5%": ef05,
            "EF_10%": ef10,
            "EF_20%": ef20,
        },
        "classification": clf_metrics,
    }

    # 2. Baselines Comparison
    baselines = evaluate_baselines(records)
    with open(BASELINES_CSV, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(baselines[0].keys()))
        writer.writeheader()
        for b in baselines:
            writer.writerow(b)
    logger.info(f"Saved baseline comparison to: {BASELINES_CSV}")

    # 3. Ablation Study
    ablations = evaluate_ablation(records)
    with open(ABLATION_CSV, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(ablations[0].keys()))
        writer.writeheader()
        for a in ablations:
            writer.writerow(a)
    logger.info(f"Saved ablation study to: {ABLATION_CSV}")

    # 4. Confidence Stratification Analysis
    conf_analysis = evaluate_confidence_bins(records)
    with open(CONFIDENCE_CSV, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(conf_analysis[0].keys()))
        writer.writeheader()
        for c in conf_analysis:
            writer.writerow(c)
    logger.info(f"Saved confidence analysis to: {CONFIDENCE_CSV}")

    # 5. Summary JSON
    summary = {
        "framework": "MIIS-1.0 Validation Engine",
        "benchmark_dataset": "data/validation/processed/benchmark.csv",
        "sample_size": len(records),
        "random_seed": 42,
        "bootstrap_iterations": 1000,
        "overall_performance": overall_metrics,
        "baselines": baselines,
        "ablations": ablations,
        "confidence_calibration": conf_analysis,
    }

    with open(SUMMARY_JSON, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    logger.info(f"Saved full evaluation summary JSON to: {SUMMARY_JSON}")

    return summary


if __name__ == "__main__":
    run_evaluation()

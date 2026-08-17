"""
Unit tests for MIIS-1.0 Benchmark Execution, Metrics Engine, and Validation Suite.
"""

import os
from pathlib import Path
import pytest

from validation.metrics import (
    compute_bootstrap_ci,
    compute_classification_metrics,
    compute_enrichment_factor,
    compute_pearson_correlation,
    compute_spearman_correlation,
)
from validation.evaluate import evaluate_baselines, evaluate_ablation, evaluate_confidence_bins
from validation.failure_analysis import analyze_failure_modes

BASE_DIR = Path(__file__).resolve().parent.parent
RESULTS_DIR = BASE_DIR / "validation" / "results"
FIGURES_DIR = RESULTS_DIR / "figures"


def test_spearman_and_pearson_correlation():
    x = [1.0, 2.0, 3.0, 4.0, 5.0]
    y = [10.0, 20.0, 30.0, 40.0, 50.0]

    rho, pval = compute_spearman_correlation(x, y)
    assert rho == 1.0
    assert pval < 0.01

    r, pval_r = compute_pearson_correlation(x, y)
    assert r == 1.0
    assert pval_r < 0.01

    # Inverted correlation
    y_rev = [50.0, 40.0, 30.0, 20.0, 10.0]
    rho_rev, _ = compute_spearman_correlation(x, y_rev)
    assert rho_rev == -1.0


def test_enrichment_factor():
    scores = [90.0, 85.0, 80.0, 75.0, 70.0, 65.0, 60.0, 55.0, 50.0, 45.0]
    ground_truth = [9.0, 8.5, 8.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0]  # 3 actives (>=7.0) out of 10

    # Top 30% contains 3 items (all 3 actives)
    # Prevalence = 3/10 = 0.30; Top 30% precision = 3/3 = 1.0 -> EF = 1.0 / 0.30 = 3.333
    ef = compute_enrichment_factor(scores, ground_truth, fraction=0.30, active_threshold=7.0)
    assert ef == pytest.approx(3.333, abs=0.01)


def test_classification_metrics():
    scores = [85.0, 80.0, 75.0, 30.0, 25.0]
    ground_truth = [9.0, 8.5, 8.0, 4.0, 3.5]  # 3 actives, 2 inactives

    metrics = compute_classification_metrics(scores, ground_truth, active_threshold=7.0)
    assert metrics["roc_auc"] == 1.0
    assert metrics["pr_auc"] is not None
    assert metrics["precision"] is not None
    assert metrics["recall"] is not None
    assert metrics["f1"] is not None


def test_bootstrap_ci():
    scores = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0]
    ground_truth = [2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0]

    pt, lo, hi = compute_bootstrap_ci(
        scores,
        ground_truth,
        lambda s, y: compute_spearman_correlation(s, y)[0],
        n_bootstraps=100,
        confidence_level=0.95,
        seed=42,
    )
    assert pt == 1.0
    assert lo <= pt <= hi


def test_baselines_and_ablation_logic():
    mock_records = [
        {
            "compound_id": "C1",
            "compound_name": "Mol1",
            "smiles": "CC",
            "target_symbol": "EGFR",
            "experimental_affinity": 8.5,
            "bioactivity_class": "Active",
            "predicted_pkd": 8.0,
            "affinity_norm_score": 80.0,
            "docking_norm_score": 75.0,
            "admet_norm_score": 90.0,
            "druglikeness_norm_score": 85.0,
            "target_confidence_norm_score": 92.0,
            "total_penalties": 0.0,
            "miis_raw_score": 82.0,
            "miis_score": 82.0,
            "miis_confidence": 0.92,
            "priority": "HIGH",
        },
        {
            "compound_id": "C2",
            "compound_name": "Mol2",
            "smiles": "CCC",
            "target_symbol": "EGFR",
            "experimental_affinity": 4.0,
            "bioactivity_class": "Inactive",
            "predicted_pkd": 5.0,
            "affinity_norm_score": 20.0,
            "docking_norm_score": 30.0,
            "admet_norm_score": 60.0,
            "druglikeness_norm_score": 50.0,
            "target_confidence_norm_score": 92.0,
            "total_penalties": 0.0,
            "miis_raw_score": 45.0,
            "miis_score": 45.0,
            "miis_confidence": 0.90,
            "priority": "LOW",
        },
        {
            "compound_id": "C3",
            "compound_name": "Mol3",
            "smiles": "CCCC",
            "target_symbol": "EGFR",
            "experimental_affinity": 7.5,
            "bioactivity_class": "Active",
            "predicted_pkd": 7.0,
            "affinity_norm_score": 65.0,
            "docking_norm_score": 60.0,
            "admet_norm_score": 80.0,
            "druglikeness_norm_score": 70.0,
            "target_confidence_norm_score": 92.0,
            "total_penalties": 0.0,
            "miis_raw_score": 70.0,
            "miis_score": 70.0,
            "miis_confidence": 0.91,
            "priority": "MODERATE",
        },
    ]

    baselines = evaluate_baselines(mock_records)
    assert len(baselines) == 6
    assert any(b["Method"] == "MIIS-1.0 (Full Layer)" for b in baselines)

    ablations = evaluate_ablation(mock_records)
    assert len(ablations) == 6

    conf_bins = evaluate_confidence_bins(mock_records)
    assert len(conf_bins) == 5


def test_generated_figures_exist():
    expected_figures = [
        "01_miis_vs_experimental_affinity.png",
        "02_predicted_affinity_vs_experimental_affinity.png",
        "03_miis_ranking_distribution.png",
        "04_top_k_enrichment.png",
        "05_miis_vs_baselines.png",
        "06_ablation_comparison.png",
        "07_confidence_vs_prediction_error.png",
        "08_experimental_affinity_distribution.png",
    ]
    for fig in expected_figures:
        fig_path = FIGURES_DIR / fig
        assert fig_path.exists(), f"Missing expected figure: {fig}"
        assert fig_path.stat().st_size > 1000, f"Figure is unexpectedly empty: {fig}"

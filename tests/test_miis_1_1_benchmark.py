"""
Unit and integration tests for MIIS-1.1 Scientific Re-Benchmark & Evaluation.
"""

import csv
import inspect
from pathlib import Path
import pytest
import pandas as pd

from intelligence.models import ScoringVersion
from intelligence.scoring import calculate_miis
from intelligence.target_profiles import TargetClass, resolve_target_class
from validation.evaluate_miis_1_1 import (
    _extract_structural_reference_score,
    calculate_metrics_for_method,
    run_v10_and_v11_benchmark,
)

BASE_DIR = Path(__file__).resolve().parent.parent
BENCHMARK_CSV = BASE_DIR / "data" / "validation" / "processed" / "benchmark.csv"
PREDICTIONS_CSV = BASE_DIR / "validation" / "results" / "miis_v10_vs_v11_predictions.csv"


def test_miis_1_0_baseline_invariance():
    """Verify MIIS-1.0 baseline scoring logic remains completely unchanged."""
    res = calculate_miis(
        affinity_data={"pkd": 8.0, "probability": 0.90},
        docking_data={"binding_energy": -8.5},
        admet_data={"solubility": {"logs": -2.0}},
        descriptors={"molecular_weight": 350.0, "logp": 2.5, "rotatable_bonds": 4, "tpsa": 60.0, "qed": 0.70},
        target_symbol="EGFR",
        version="MIIS-1.0",
    )
    assert res.version == "MIIS-1.0"
    assert res.target_class is None
    assert res.score >= 70.0


def test_miis_1_1_deterministic_output():
    """Verify MIIS-1.1 produces deterministic outputs for identical inputs."""
    kwargs = {
        "affinity_data": {"pkd": 8.5, "probability": 0.92},
        "docking_data": {"binding_energy": -9.0},
        "admet_data": {"solubility": {"logs": -2.2}},
        "descriptors": {"molecular_weight": 450.0, "logp": 3.0, "rotatable_bonds": 6, "tpsa": 70.0, "qed": 0.75},
        "target_symbol": "BRAF",
        "version": "MIIS-1.1",
    }
    run1 = calculate_miis(**kwargs)
    run2 = calculate_miis(**kwargs)

    assert run1.score == run2.score
    assert run1.confidence == run2.confidence
    assert run1.engagement_gate_passed == run2.engagement_gate_passed
    assert run1.target_class == run2.target_class
    assert run1.gating_factor == run2.gating_factor


def test_benchmark_reproducibility():
    """Verify benchmark run produces identical metrics when evaluated twice with seed=42."""
    df1, _ = run_v10_and_v11_benchmark(BENCHMARK_CSV)
    df2, _ = run_v10_and_v11_benchmark(BENCHMARK_CSV)

    assert df1["miis_v10"].tolist() == df2["miis_v10"].tolist()
    assert df1["miis_v11"].tolist() == df2["miis_v11"].tolist()

    gt = df1["experimental_affinity"].tolist()
    m1 = calculate_metrics_for_method(df1["miis_v11"].tolist(), gt, seed=42)
    m2 = calculate_metrics_for_method(df2["miis_v11"].tolist(), gt, seed=42)

    assert m1["spearman"] == m2["spearman"]
    assert m1["spearman_ci"] == m2["spearman_ci"]
    assert m1["roc_auc"] == m2["roc_auc"]
    assert m1["ef_10"] == m2["ef_10"]


def test_structural_reference_uses_nested_docking_payload():
    """Regression guard against silently substituting a constant missing-score default."""
    assert _extract_structural_reference_score({"docking": {"binding_energy": -7.4}}) == -7.4


def test_no_experimental_affinity_leakage():
    """Verify that intelligence scoring code does not access benchmark experimental labels."""
    import intelligence.evidence_fusion as ef
    import intelligence.scoring as sc
    import intelligence.target_profiles as tp

    for module in [ef, sc, tp]:
        source = inspect.getsource(module)
        assert "experimental_affinity" not in source
        assert "normalized_affinity" not in source
        assert "benchmark.csv" not in source
        assert "bioactivity_class" not in source


def test_predictions_schema():
    """Verify generated miis_v10_vs_v11_predictions.csv has the required columns."""
    assert PREDICTIONS_CSV.exists()
    df = pd.read_csv(PREDICTIONS_CSV)
    expected_cols = [
        "compound",
        "target",
        "experimental_affinity",
        "experimental_class",
        "docking_score",
        "miis_v10",
        "miis_v11",
        "v11_target_evidence",
        "v11_engagement_gate",
        "v11_confidence",
        "v11_target_class",
        "v11_priority",
    ]
    for col in expected_cols:
        assert col in df.columns
    assert len(df) == 25


def test_target_classification_consistency():
    """Verify target classes are deterministically resolved across target families."""
    targets_map = {
        "EGFR": TargetClass.KINASE,
        "BRAF": TargetClass.KINASE,
        "ABL1": TargetClass.KINASE,
        "COX2": TargetClass.ENZYME,
        "DRD2": TargetClass.GPCR,
        "BACE1": TargetClass.PROTEASE,
    }
    for symbol, exp_class in targets_map.items():
        assert resolve_target_class(symbol) == exp_class

"""Regression tests for offline scientific validation and report artifacts.

All data here are tiny synthetic fixtures for testing the pipeline, not
experimental evidence or new scientific results.
"""
import csv
import json
import sys
import zipfile

import pytest

from validation import audit_bindingdb_validation_package as audit
from validation import failure_analysis, visualize_results as charts


def write_csv(path, records):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def test_validation_figures_from_csv(tmp_path, monkeypatch):
    predictions = [
        {"compound_name": "Fixture A", "experimental_affinity": 8.0,
         "miis_score": 85.0, "predicted_pkd": 7.6, "bioactivity_class": "Active"},
        {"compound_name": "Fixture B", "experimental_affinity": 6.0,
         "miis_score": 60.0, "predicted_pkd": "", "bioactivity_class": "Moderate"},
        {"compound_name": "Fixture C", "experimental_affinity": 3.5,
         "miis_score": 25.0, "predicted_pkd": 4.1, "bioactivity_class": "Inactive"},
    ]
    baseline = [{"Method": "Reference", "Spearman_rho": 0.5, "ROC_AUC": 0.7},
                {"Method": "Undefined AUC", "Spearman_rho": 0.0, "ROC_AUC": ""}]
    ablation = [{"Ablation_Variant": "Full", "Spearman_rho": 0.5, "ROC_AUC": 0.7},
                {"Ablation_Variant": "Reduced", "Spearman_rho": 0.0, "ROC_AUC": ""}]
    confidence = [{"Confidence_Bin": "High", "Compound_Count": 2, "Mean_Absolute_Error_Pts": 4.5},
                  {"Confidence_Bin": "Empty", "Compound_Count": 0, "Mean_Absolute_Error_Pts": ""}]
    for attr, rows in [
        ("PREDICTIONS_CSV", predictions), ("BASELINES_CSV", baseline),
        ("ABLATION_CSV", ablation), ("CONFIDENCE_CSV", confidence),
    ]:
        path = tmp_path / (attr.lower() + ".csv")
        write_csv(path, rows)
        monkeypatch.setattr(charts, attr, path)
    figures = tmp_path / "figures"
    monkeypatch.setattr(charts, "FIGURES_DIR", figures)
    charts.generate_all_figures()

    expected = {
        "01_miis_vs_experimental_affinity.png",
        "02_predicted_affinity_vs_experimental_affinity.png",
        "03_miis_ranking_distribution.png",
        "04_top_k_enrichment.png",
        "05_miis_vs_baselines.png",
        "06_ablation_comparison.png",
        "07_confidence_vs_prediction_error.png",
        "08_experimental_affinity_distribution.png",
    }
    assert {path.name for path in figures.iterdir()} == expected
    for path in figures.iterdir():
        pixels = charts.plt.imread(path)
        assert pixels.ndim == 3
        assert pixels.shape[0] > 100 and pixels.shape[1] > 100
        assert pixels.std() > 0.01
    assert not charts.plt.get_fignums()


def test_failure_analysis_distinguishes_error_modes(tmp_path):
    base = {"target_symbol": "TEST", "docking_norm_score": 50,
            "admet_norm_score": 60, "total_penalties": 0, "predicted_pkd": 6.0}
    predictions = [
        dict(base, compound_name="false positive", miis_score=80,
             experimental_affinity=4.0, affinity_norm_score=80, druglikeness_norm_score=80),
        dict(base, compound_name="false negative", miis_score=50,
             experimental_affinity=8.0, affinity_norm_score=40, druglikeness_norm_score=40),
        dict(base, compound_name="conflict", miis_score=65,
             experimental_affinity=6.0, affinity_norm_score=90, druglikeness_norm_score=20),
        dict(base, compound_name="ordinary", miis_score=65,
             experimental_affinity=6.0, affinity_norm_score=60, druglikeness_norm_score=60),
    ]
    source = tmp_path / "predictions.csv"
    write_csv(source, predictions)
    output = tmp_path / "nested" / "failures.csv"
    rows = failure_analysis.analyze_failure_modes(source, output)
    assert [row["Compound"] for row in rows] == ["false positive", "false negative", "conflict"]
    assert [row["Category"].split(" (")[0] for row in rows] == [
        "False Positive", "False Negative", "Conflicting Evidence",
    ]
    with output.open(encoding="utf-8") as handle:
        exported = list(csv.DictReader(handle))
    assert [row["Compound"] for row in exported] == [row["Compound"] for row in rows]


def test_bindingdb_audit_counts_unique_overlap_and_refuses_external_claim(tmp_path, monkeypatch):
    dataset = tmp_path / "training.csv"
    write_csv(dataset, [{"source_record_id": "123:KI"},
                        {"source_record_id": "456:KI"},
                        {"source_record_id": "123:KI"},
                        {"source_record_id": ""}])
    archive = tmp_path / "validation.zip"
    header = "BindingDB Reactant_set_id\tKi (nM)\tCuration/DataSource\n"
    with zipfile.ZipFile(archive, "w") as handle:
        handle.writestr("part1.tsv", header + "123\t10\tA\n123\t20\tA\n789\t30\tB\n")
        handle.writestr("part2.tsv", header + "999\t\t\n")
        handle.writestr("README.txt", "Not a data member")
    result = audit.audit_package(dataset, archive)
    assert result["training_record_count"] == 2
    assert result["candidate_tsv_members"] == 2
    assert result["candidate_rows"] == 4
    assert result["candidate_rows_with_ki"] == 3
    assert result["candidate_curation_sources"] == {"A": 2, "B": 1, "missing": 1}
    assert result["exact_overlapping_training_records"] == 1
    assert result["overlap_fraction_of_training_records"] == pytest.approx(0.5)
    assert result["independence_assessment"] == "not_independent"
    assert result["external_evaluation_permitted"] is False

    output = tmp_path / "reports" / "audit.json"
    monkeypatch.setattr(sys, "argv", [
        "audit", "--dataset", str(dataset), "--validation-zip", str(archive),
        "--output", str(output),
    ])
    audit.main()
    assert json.loads(output.read_text(encoding="utf-8")) == result

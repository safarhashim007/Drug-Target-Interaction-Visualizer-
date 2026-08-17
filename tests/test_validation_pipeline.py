"""
Unit tests for the MIIS Validation & Data Preparation Pipeline.
"""

import os
from pathlib import Path
import pytest

from validation.data_preparation import (
    calculate_paffinity,
    classify_bioactivity,
    normalize_to_molar,
    prepare_benchmark_dataset,
    process_record,
    sanitize_and_canonicalize_smiles,
)


def test_normalize_to_molar_units():
    # 1 nM = 1e-9 M
    assert normalize_to_molar(1.0, "nM") == pytest.approx(1e-9)
    # 10 uM = 1e-5 M
    assert normalize_to_molar(10.0, "uM") == pytest.approx(1e-5)
    # 5 mM = 5e-3 M
    assert normalize_to_molar(5.0, "mM") == pytest.approx(5e-3)
    # 1 M = 1 M
    assert normalize_to_molar(1.0, "M") == pytest.approx(1.0)
    # Invalid or non-positive
    assert normalize_to_molar(0.0, "nM") is None
    assert normalize_to_molar(-5.0, "nM") is None
    assert normalize_to_molar(10.0, "unknown_unit") is None


def test_calculate_paffinity():
    # 1 nM (1e-9 M) -> pAffinity = 9.0
    assert calculate_paffinity(1e-9) == 9.0
    # 100 nM (1e-7 M) -> pAffinity = 7.0
    assert calculate_paffinity(1e-7) == 7.0
    # 1 uM (1e-6 M) -> pAffinity = 6.0
    assert calculate_paffinity(1e-6) == 6.0
    # None or non-positive
    assert calculate_paffinity(0.0) is None
    assert calculate_paffinity(-1.0) is None


def test_classify_bioactivity():
    assert classify_bioactivity(9.4) == "Active"
    assert classify_bioactivity(7.0) == "Active"
    assert classify_bioactivity(6.5) == "Moderate"
    assert classify_bioactivity(5.0) == "Moderate"
    assert classify_bioactivity(4.8) == "Inactive"
    assert classify_bioactivity(3.2) == "Inactive"


def test_sanitize_and_canonicalize_smiles():
    # Aspirin
    raw = "CC(=O)Oc1ccccc1C(=O)O"
    canon = sanitize_and_canonicalize_smiles(raw)
    assert canon is not None
    assert "C" in canon and "O" in canon

    # Invalid SMILES
    assert sanitize_and_canonicalize_smiles("invalid_smiles_xyz_123") is None
    assert sanitize_and_canonicalize_smiles("") is None
    assert sanitize_and_canonicalize_smiles(None) is None


def test_process_record_valid():
    raw = {
        "compound_id": "CHEMBL28",
        "compound_name": "Gefitinib",
        "smiles": "COC1=C(C=C2C(=C1)N=CN=C2NC3=CC(=C(C=C3)F)Cl)OCCCN4CCOCC4",
        "target_id": "P00533",
        "target_symbol": "EGFR",
        "target_name": "Epidermal Growth Factor Receptor",
        "experimental_value": 0.4,
        "experimental_type": "IC50",
        "experimental_unit": "nM",
        "source": "ChEMBL (CHEMBL28)",
    }
    processed, err = process_record(raw)
    assert err is None
    assert processed is not None
    assert processed["compound_id"] == "CHEMBL28"
    assert processed["target_symbol"] == "EGFR"
    assert processed["normalized_affinity"] == pytest.approx(9.398, abs=0.01)
    assert processed["bioactivity_class"] == "Active"


def test_process_record_invalid():
    # Missing target
    raw_missing_tgt = {
        "compound_id": "C1",
        "smiles": "CC(=O)O",
        "target_symbol": "",
        "experimental_value": 10.0,
    }
    proc, err = process_record(raw_missing_tgt)
    assert proc is None
    assert "target" in err.lower()

    # Invalid SMILES
    raw_bad_smiles = {
        "compound_id": "C2",
        "smiles": "NOT_A_SMILES",
        "target_symbol": "EGFR",
        "experimental_value": 10.0,
    }
    proc, err = process_record(raw_bad_smiles)
    assert proc is None
    assert "smiles" in err.lower()


def test_prepare_benchmark_dataset_execution(tmp_path: Path):
    out_csv = tmp_path / "test_benchmark.csv"
    records = prepare_benchmark_dataset(output_csv_path=out_csv)
    assert len(records) > 0
    assert os.path.exists(out_csv)

    # Verify CSV file is non-empty and contains expected columns
    with open(out_csv, "r", encoding="utf-8") as f:
        header = f.readline().strip().split(",")
        assert "compound_id" in header
        assert "smiles" in header
        assert "target_symbol" in header
        assert "normalized_affinity" in header
        assert "bioactivity_class" in header

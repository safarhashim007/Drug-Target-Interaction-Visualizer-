"""
Deterministic Data Preparation Pipeline for MIIS Benchmark Evaluation.

Ingests raw experimental affinity records, performs RDKit sanitization, canonicalizes SMILES,
normalizes diverse affinity units to logarithmic pAffinity (-log10(M)), handles duplicates,
filters outliers, and produces a validated benchmark CSV dataset.
"""

import csv
import json
import logging
import math
import os
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from rdkit import Chem

# Configure logger
logger = logging.getLogger("validation.data_preparation")
if not logger.handlers:
    handler = logging.StreamHandler()
    formatter = logging.Formatter("[%(asctime)s] [%(levelname)s] %(name)s: %(message)s")
    handler.setFormatter(formatter)
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)

# Default File Paths
BASE_DIR = Path(__file__).resolve().parent.parent
DEFAULT_RAW_PATH = BASE_DIR / "data" / "validation" / "raw" / "experimental_affinity_records.json"
DEFAULT_PROCESSED_DIR = BASE_DIR / "data" / "validation" / "processed"
DEFAULT_OUTPUT_CSV = DEFAULT_PROCESSED_DIR / "benchmark.csv"


def normalize_to_molar(val: float, unit: str) -> Optional[float]:
    """
    Convert raw experimental affinity value and unit into Molar (M).

    Supported units: nM, uM, µM, mM, M, pM.
    Returns None if value is non-positive or unit is unsupported.
    """
    if val is None or val <= 0:
        return None

    unit_clean = unit.strip().lower()
    if unit_clean in ("nm", "nanomolar"):
        return val * 1e-9
    elif unit_clean in ("um", "µm", "micromolar"):
        return val * 1e-6
    elif unit_clean in ("mm", "millimolar"):
        return val * 1e-3
    elif unit_clean in ("m", "molar"):
        return val
    elif unit_clean in ("pm", "picomolar"):
        return val * 1e-12
    else:
        logger.warning(f"Unrecognized experimental unit: '{unit}'")
        return None


def calculate_paffinity(molar_val: float) -> Optional[float]:
    """
    Calculate negative logarithmic affinity: pAffinity = -log10(molar_val).
    """
    if molar_val is None or molar_val <= 0:
        return None
    try:
        return round(-math.log10(molar_val), 3)
    except (ValueError, OverflowError):
        return None


def classify_bioactivity(paffinity: float) -> str:
    """
    Categorize continuous pAffinity into standard pharmacological tiers.
    - Active: pAffinity >= 7.0 (<= 100 nM)
    - Moderate: 5.0 <= pAffinity < 7.0 (100 nM - 10 uM)
    - Inactive: pAffinity < 5.0 (> 10 uM)
    """
    if paffinity >= 7.0:
        return "Active"
    elif paffinity >= 5.0:
        return "Moderate"
    else:
        return "Inactive"


def sanitize_and_canonicalize_smiles(raw_smiles: str) -> Optional[str]:
    """
    Validate and return canonicalized SMILES representation using RDKit.
    Returns None if SMILES is unparseable or fails chemical valence rules.
    """
    if not raw_smiles or not isinstance(raw_smiles, str):
        return None
    clean = raw_smiles.strip()
    if not clean:
        return None

    try:
        mol = Chem.MolFromSmiles(clean)
        if mol is None:
            return None
        return Chem.MolToSmiles(mol, canonical=True)
    except Exception as e:
        logger.debug(f"RDKit parse failed for SMILES '{clean}': {e}")
        return None


def process_record(raw: Dict[str, Any]) -> Tuple[Optional[Dict[str, Any]], Optional[str]]:
    """
    Validate, normalize, and process a single raw experimental bioactivity record.

    Returns:
        Tuple of (processed_dict_or_None, exclusion_reason_or_None)
    """
    compound_id = str(raw.get("compound_id", "")).strip()
    compound_name = str(raw.get("compound_name", "")).strip() or compound_id
    raw_smiles = raw.get("smiles", "")
    target_id = str(raw.get("target_id", "")).strip()
    target_symbol = str(raw.get("target_symbol", "")).strip().upper()
    target_name = str(raw.get("target_name", "")).strip() or target_symbol
    exp_val = raw.get("experimental_value")
    exp_type = str(raw.get("experimental_type", "IC50")).strip().upper()
    exp_unit = str(raw.get("experimental_unit", "nM")).strip()
    source = str(raw.get("source", "Benchmark")).strip()

    # 1. Validate Target Symbol
    if not target_symbol:
        return None, "Missing target symbol"

    # 2. Validate & Canonicalize SMILES
    canonical_smiles = sanitize_and_canonicalize_smiles(raw_smiles)
    if not canonical_smiles:
        return None, f"Invalid chemical structure/SMILES '{raw_smiles}'"

    # 3. Validate & Convert Experimental Value
    try:
        num_val = float(exp_val)
    except (ValueError, TypeError):
        return None, f"Non-numeric experimental value: '{exp_val}'"

    molar_val = normalize_to_molar(num_val, exp_unit)
    if molar_val is None:
        return None, f"Invalid concentration or unsupported unit: {num_val} {exp_unit}"

    paffinity = calculate_paffinity(molar_val)
    if paffinity is None:
        return None, f"Failed to compute pAffinity from molar value: {molar_val}"

    # 4. Outlier Filter (Unphysical artifacts outside 2.0 - 14.0)
    if paffinity < 2.0 or paffinity > 14.0:
        return None, f"Unphysical outlier pAffinity ({paffinity:.2f})"

    bioactivity_class = classify_bioactivity(paffinity)

    processed = {
        "compound_id": compound_id,
        "compound_name": compound_name,
        "smiles": canonical_smiles,
        "target_id": target_id,
        "target_symbol": target_symbol,
        "target_name": target_name,
        "experimental_value": num_val,
        "experimental_type": exp_type,
        "experimental_unit": exp_unit,
        "normalized_affinity": paffinity,
        "bioactivity_class": bioactivity_class,
        "source": source,
    }
    return processed, None


def prepare_benchmark_dataset(
    raw_json_path: Path = DEFAULT_RAW_PATH,
    output_csv_path: Path = DEFAULT_OUTPUT_CSV,
) -> List[Dict[str, Any]]:
    """
    Run full deterministic data cleaning pipeline and generate benchmark CSV.

    Args:
        raw_json_path: Path to input JSON containing raw experimental records.
        output_csv_path: Path to output CSV file for cleaned benchmark records.

    Returns:
        List of cleaned, deduplicated benchmark record dictionaries.
    """
    logger.info(f"Starting MIIS benchmark data preparation from: {raw_json_path}")

    if not os.path.exists(raw_json_path):
        raise FileNotFoundError(f"Raw benchmark input file not found: {raw_json_path}")

    with open(raw_json_path, "r", encoding="utf-8") as f:
        raw_records = json.load(f)

    logger.info(f"Loaded {len(raw_records)} raw experimental records.")

    cleaned_records: List[Dict[str, Any]] = []
    seen_pairs: Dict[Tuple[str, str], Dict[str, Any]] = {}
    exclusions: List[Tuple[str, str]] = []

    for idx, raw in enumerate(raw_records):
        processed, error = process_record(raw)
        if error:
            cid = raw.get("compound_id", f"Record_{idx}")
            exclusions.append((cid, error))
            logger.warning(f"Excluded record '{cid}': {error}")
            continue

        # Handle Duplicate Compound-Target Pairs
        pair_key = (processed["smiles"], processed["target_symbol"])
        if pair_key in seen_pairs:
            existing = seen_pairs[pair_key]
            # Average concordant measurements
            avg_paff = round((existing["normalized_affinity"] + processed["normalized_affinity"]) / 2.0, 3)
            existing["normalized_affinity"] = avg_paff
            existing["bioactivity_class"] = classify_bioactivity(avg_paff)
            logger.info(f"Concordant duplicate merged for ({processed['compound_name']}, {processed['target_symbol']}) -> avg pAffinity = {avg_paff}")
        else:
            seen_pairs[pair_key] = processed
            cleaned_records.append(processed)

    # Ensure output directory exists
    output_csv_path.parent.mkdir(parents=True, exist_ok=True)

    # Write Processed Benchmark CSV
    fieldnames = [
        "compound_id",
        "compound_name",
        "smiles",
        "target_id",
        "target_symbol",
        "target_name",
        "experimental_value",
        "experimental_type",
        "experimental_unit",
        "normalized_affinity",
        "bioactivity_class",
        "source",
    ]

    with open(output_csv_path, "w", newline="", encoding="utf-8") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        for record in cleaned_records:
            writer.writerow(record)

    logger.info(
        f"Benchmark preparation complete. "
        f"Total Ingested: {len(raw_records)} | Cleaned & Verified: {len(cleaned_records)} | "
        f"Exclusions: {len(exclusions)} | Saved to: {output_csv_path}"
    )
    return cleaned_records


if __name__ == "__main__":
    prepare_benchmark_dataset()

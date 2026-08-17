"""
Benchmark Execution Pipeline for Molevia Interaction Intelligence Score (MIIS-1.0).

Iterates through all validated benchmark compound-target pairs, runs the real Molevia
computational prediction pipeline (affinity, docking, ADMET, descriptors, target curation),
and feeds actual model outputs into the production MIIS-1.0 scoring engine.
Outputs results to validation/results/predictions.csv.
"""

import csv
import json
import logging
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

BASE_DIR = Path(__file__).resolve().parent.parent
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))

from rdkit import Chem

from ai.binding_affinity import predict_binding_affinity
from ai.docking import dock_molecule
from ai.druglikeness import evaluate_drug_likeness
from ai.inference import predict_admet
from ai.target_database import get_target_info
from intelligence.scoring import calculate_miis
from services.descriptor_service import calculate_descriptors

# Configure logger
logger = logging.getLogger("validation.run_benchmark")
if not logger.handlers:
    handler = logging.StreamHandler()
    formatter = logging.Formatter("[%(asctime)s] [%(levelname)s] %(name)s: %(message)s")
    handler.setFormatter(formatter)
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)

BASE_DIR = Path(__file__).resolve().parent.parent
BENCHMARK_CSV = BASE_DIR / "data" / "validation" / "processed" / "benchmark.csv"
RESULTS_DIR = BASE_DIR / "validation" / "results"
OUTPUT_PREDICTIONS_CSV = RESULTS_DIR / "predictions.csv"


def run_benchmark_for_dataset(
    benchmark_csv_path: Path = BENCHMARK_CSV,
    output_predictions_path: Path = OUTPUT_PREDICTIONS_CSV,
) -> List[Dict[str, Any]]:
    """
    Execute complete MIIS computational pipeline across all benchmark instances.

    Returns:
        List of prediction result dictionaries.
    """
    logger.info(f"Loading benchmark dataset from: {benchmark_csv_path}")

    if not os.path.exists(benchmark_csv_path):
        raise FileNotFoundError(f"Processed benchmark CSV not found: {benchmark_csv_path}")

    with open(benchmark_csv_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        records = list(reader)

    logger.info(f"Loaded {len(records)} benchmark compound-target pairs for evaluation.")

    predictions: List[Dict[str, Any]] = []

    for idx, rec in enumerate(records, start=1):
        compound_id = rec["compound_id"]
        compound_name = rec["compound_name"]
        smiles = rec["smiles"]
        target_symbol = rec["target_symbol"].strip().upper()
        target_id = rec["target_id"]
        exp_affinity = float(rec["normalized_affinity"])
        bioactivity_class = rec["bioactivity_class"]

        logger.info(f"[{idx}/{len(records)}] Evaluating {compound_name} against target {target_symbol}...")

        available_modalities_list: List[str] = []

        # 1. RDKit Physicochemical Descriptors & Drug-likeness
        mol = Chem.MolFromSmiles(smiles)
        if mol:
            descriptors = calculate_descriptors(mol)
            druglikeness_eval = evaluate_drug_likeness(mol)
            available_modalities_list.append("drug_likeness")
        else:
            descriptors = {}
            druglikeness_eval = {}

        # 2. Target Biological Curation Evidence & FASTA
        target_info = get_target_info(target_symbol)
        if target_info:
            available_modalities_list.append("target_confidence")
            target_fasta = target_info.get("fasta", "")
        else:
            target_fasta = ""

        # 3. Deep Learning / ML Sequence-Based Binding Affinity
        if target_fasta:
            try:
                affinity_data = predict_binding_affinity(smiles, target_fasta)
                available_modalities_list.append("binding_affinity")
            except Exception as e:
                logger.warning(f"Binding affinity prediction failed for {compound_name}: {e}")
                affinity_data = None
        else:
            affinity_data = None

        # 4. Structure-Based Molecular Docking
        try:
            docking_data = dock_molecule(smiles, target_symbol)
            available_modalities_list.append("docking_quality")
        except Exception as e:
            logger.warning(f"Docking simulation failed for {compound_name}: {e}")
            docking_data = None

        # 5. Multi-Parameter ADMET Safety Profiling
        try:
            admet_data = predict_admet(smiles)
            available_modalities_list.append("admet_safety")
        except Exception as e:
            logger.warning(f"ADMET prediction failed for {compound_name}: {e}")
            admet_data = None

        # 6. Execute Production MIIS-1.0 Scoring Engine Directly
        miis_result = calculate_miis(
            affinity_data=affinity_data,
            docking_data=docking_data,
            admet_data=admet_data,
            descriptors=descriptors,
            druglikeness_eval=druglikeness_eval,
            target_data=target_info,
            target_symbol=target_symbol,
            compound_smiles=smiles,
            compound_name=compound_name,
        )

        pred_aff_val = miis_result.components["binding_affinity"].raw_value.get("pkd")
        dock_energy_val = miis_result.components["docking_quality"].raw_value.get("binding_energy_kcal_mol")

        pred_row = {
            "compound_id": compound_id,
            "compound_name": compound_name,
            "smiles": smiles,
            "target_id": target_id,
            "target_symbol": target_symbol,
            "experimental_affinity": exp_affinity,
            "bioactivity_class": bioactivity_class,
            "predicted_pkd": round(pred_aff_val, 2) if pred_aff_val is not None else None,
            "docking_energy_kcal_mol": round(dock_energy_val, 2) if dock_energy_val is not None else None,
            "affinity_norm_score": miis_result.components["binding_affinity"].normalized_score,
            "docking_norm_score": miis_result.components["docking_quality"].normalized_score,
            "admet_norm_score": miis_result.components["admet_safety"].normalized_score,
            "druglikeness_norm_score": miis_result.components["drug_likeness"].normalized_score,
            "target_confidence_norm_score": miis_result.components["target_confidence"].normalized_score,
            "total_penalties": miis_result.total_penalty_deduction,
            "miis_raw_score": miis_result.raw_score,
            "miis_score": miis_result.score,
            "miis_confidence": miis_result.confidence,
            "priority": miis_result.priority.value,
            "priority_label": miis_result.priority_label,
            "available_modalities_count": len(available_modalities_list),
            "available_modalities": ";".join(available_modalities_list),
        }
        predictions.append(pred_row)

    # Ensure output directory exists
    output_predictions_path.parent.mkdir(parents=True, exist_ok=True)

    # Save to CSV
    fieldnames = list(predictions[0].keys())
    with open(output_predictions_path, "w", newline="", encoding="utf-8") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        for p in predictions:
            writer.writerow(p)

    logger.info(
        f"Benchmark execution complete. Successfully evaluated {len(predictions)} compounds. "
        f"Saved predictions to: {output_predictions_path}"
    )
    return predictions


if __name__ == "__main__":
    run_benchmark_for_dataset()

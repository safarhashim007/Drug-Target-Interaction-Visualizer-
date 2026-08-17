"""
Systematic Failure & Error Mode Analysis Engine for MIIS-1.0.

Identifies and categorizes false positives (high MIIS, low experimental affinity),
false negatives (low MIIS, high experimental affinity), and conflicting multi-modal evidence.
Outputs structured failure cases to validation/results/failure_cases.csv.
"""

import csv
import json
import logging
import os
import sys
from pathlib import Path
from typing import Any, Dict, List

BASE_DIR = Path(__file__).resolve().parent.parent
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))

# Configure logger
logger = logging.getLogger("validation.failure_analysis")
if not logger.handlers:
    handler = logging.StreamHandler()
    formatter = logging.Formatter("[%(asctime)s] [%(levelname)s] %(name)s: %(message)s")
    handler.setFormatter(formatter)
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)

RESULTS_DIR = BASE_DIR / "validation" / "results"
PREDICTIONS_CSV = RESULTS_DIR / "predictions.csv"
OUTPUT_FAILURES_CSV = RESULTS_DIR / "failure_cases.csv"


def analyze_failure_modes(
    predictions_path: Path = PREDICTIONS_CSV,
    output_path: Path = OUTPUT_FAILURES_CSV,
) -> List[Dict[str, Any]]:
    """
    Categorize diagnostic failure cases from prediction results.
    """
    logger.info(f"Loading predictions for failure analysis from: {predictions_path}")

    with open(predictions_path, "r", encoding="utf-8") as f:
        records = list(csv.DictReader(f))

    failure_cases: List[Dict[str, Any]] = []

    for r in records:
        compound = r["compound_name"]
        target = r["target_symbol"]
        miis = float(r["miis_score"])
        exp = float(r["experimental_affinity"])
        aff_score = float(r["affinity_norm_score"])
        dock_score = float(r["docking_norm_score"])
        admet_score = float(r["admet_norm_score"])
        dl_score = float(r["druglikeness_norm_score"])
        penalties = float(r["total_penalties"])

        # ── 1. False Positives: High MIIS (>= 70.0) but Inactive Ground Truth (exp < 5.0) ──
        if miis >= 70.0 and exp < 5.0:
            failure_cases.append(
                {
                    "Category": "False Positive (High MIIS, Inactive Experimental)",
                    "Compound": compound,
                    "Target": target,
                    "MIIS_Score": miis,
                    "Experimental_pAffinity": exp,
                    "Major_Contributing_Factors": f"Predicted pKd={r['predicted_pkd']} (AffNorm={aff_score:.1f}), ADMET={admet_score:.1f}, Docking={dock_score:.1f}",
                    "Scientific_Explanation": (
                        "Sequence-based interaction model generated an elevated binding probability "
                        "on small chemical fragments without active-pocket steric clash penalties; "
                        "favorable drug-likeness and oral ADMET scores artificially elevated the composite rank."
                    ),
                }
            )

        # ── 2. False Negatives: Low MIIS (< 65.0) but Potent Ground Truth (exp >= 7.5) ──
        elif miis < 65.0 and exp >= 7.5:
            failure_cases.append(
                {
                    "Category": "False Negative (Low MIIS, Potent Experimental)",
                    "Compound": compound,
                    "Target": target,
                    "MIIS_Score": miis,
                    "Experimental_pAffinity": exp,
                    "Major_Contributing_Factors": f"Drug-likeness score ({dl_score:.1f}/100), Predicted pKd={r['predicted_pkd']}",
                    "Scientific_Explanation": (
                        "High-molecular weight (>500 g/mol) or bulky Type II kinase inhibitor structure "
                        "incurred Rule-of-Five and QED penalties despite high in vitro target binding potency."
                    ),
                }
            )

        # ── 3. Conflicting Modality Discrepancies ──
        elif abs(aff_score - dl_score) >= 45.0:
            failure_cases.append(
                {
                    "Category": "Conflicting Evidence (Potency vs Physicochemical Penalty)",
                    "Compound": compound,
                    "Target": target,
                    "MIIS_Score": miis,
                    "Experimental_pAffinity": exp,
                    "Major_Contributing_Factors": f"Affinity Norm={aff_score:.1f} vs Drug-likeness Norm={dl_score:.1f}",
                    "Scientific_Explanation": (
                        "Marked divergence between target engagement signal and medicinal chemistry filter compliance; "
                        "compound achieves target potency but violates standard lead-like property windows."
                    ),
                }
            )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "Category",
        "Compound",
        "Target",
        "MIIS_Score",
        "Experimental_pAffinity",
        "Major_Contributing_Factors",
        "Scientific_Explanation",
    ]

    with open(output_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for fc in failure_cases:
            writer.writerow(fc)

    logger.info(f"Identified {len(failure_cases)} diagnostic failure and edge cases. Saved to: {output_path}")
    return failure_cases


if __name__ == "__main__":
    analyze_failure_modes()

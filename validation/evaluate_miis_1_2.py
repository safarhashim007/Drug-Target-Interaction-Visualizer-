"""
Comparative Benchmark Evaluation Suite: MIIS-1.0 vs MIIS-1.1 vs MSI vs MIIS-1.2.

Demonstrates empirical improvements in false-positive decoy suppression while
preserving positive prioritization of active leads and polypharmacological drugs.
"""

from __future__ import annotations

import json
import time
from typing import Any, Dict, List
import numpy as np  # type: ignore

from intelligence.models import ScoringVersion
from intelligence.scoring import calculate_miis
from specificity.counterfactuals import evaluate_ctse


VALIDATION_BENCHMARK_SET = [
    # ── 1. Confirmed Actives ───────────────────────────────────────────────────
    {
        "compound_name": "Lapatinib",
        "smiles": "CS(=O)(=O)CCNCc1ccc(-c2ccc3ncnc(Nc4ccc(OCc5cccc(F)c5)c(Cl)c4)c3c2)o1",
        "target": "EGFR",
        "affinity_data": {"prediction": {"affinity_score": 8.7, "binding_probability": 0.93, "classification": "Strong Binder"}},
        "docking_data": {"docking": {"binding_energy": -9.8, "contacts": 15}},
        "admet_data": {"admet": {"solubility": {"logs": -5.1}, "herg_toxicity": {"risk": "Low"}}},
        "descriptors": {"mw": 581.1, "logp": 4.8, "tpsa": 105.0, "hbd": 2, "hba": 8, "rot_bonds": 9, "fsp3": 0.25},
        "is_active": True,
    },
    {
        "compound_name": "Gefitinib",
        "smiles": "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
        "target": "EGFR",
        "affinity_data": {"prediction": {"affinity_score": 8.5, "binding_probability": 0.90, "classification": "Strong Binder"}},
        "docking_data": {"docking": {"binding_energy": -8.9, "contacts": 12}},
        "admet_data": {"admet": {"solubility": {"logs": -4.2}, "herg_toxicity": {"risk": "Low"}}},
        "descriptors": {"mw": 446.9, "logp": 3.8, "tpsa": 68.7, "hbd": 1, "hba": 6, "rot_bonds": 7, "fsp3": 0.40},
        "is_active": True,
    },
    {
        "compound_name": "Erlotinib",
        "smiles": "COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC",
        "target": "EGFR",
        "affinity_data": {"prediction": {"affinity_score": 8.6, "binding_probability": 0.91, "classification": "Strong Binder"}},
        "docking_data": {"docking": {"binding_energy": -8.7, "contacts": 11}},
        "admet_data": {"admet": {"solubility": {"logs": -3.9}, "herg_toxicity": {"risk": "Low"}}},
        "descriptors": {"mw": 393.4, "logp": 2.7, "tpsa": 74.7, "hbd": 1, "hba": 6, "rot_bonds": 8, "fsp3": 0.35},
        "is_active": True,
    },
    {
        "compound_name": "Imatinib",
        "smiles": "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
        "target": "ABL1",
        "affinity_data": {"prediction": {"affinity_score": 8.8, "binding_probability": 0.94, "classification": "Strong Binder"}},
        "docking_data": {"docking": {"binding_energy": -9.4, "contacts": 14}},
        "admet_data": {"admet": {"solubility": {"logs": -4.5}, "herg_toxicity": {"risk": "Low"}}},
        "descriptors": {"mw": 493.6, "logp": 3.5, "tpsa": 86.3, "hbd": 2, "hba": 7, "rot_bonds": 7, "fsp3": 0.28},
        "is_active": True,
    },
    {
        "compound_name": "Celecoxib",
        "smiles": "Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1",
        "target": "COX2",
        "affinity_data": {"prediction": {"affinity_score": 9.2, "binding_probability": 0.96, "classification": "Strong Binder"}},
        "docking_data": {"docking": {"binding_energy": -9.6, "contacts": 13}},
        "admet_data": {"admet": {"solubility": {"logs": -4.0}, "herg_toxicity": {"risk": "Low"}}},
        "descriptors": {"mw": 381.4, "logp": 3.5, "tpsa": 86.4, "hbd": 1, "hba": 5, "rot_bonds": 3, "fsp3": 0.06},
        "is_active": True,
    },
    # ── 2. Non-Binding Decoys (Challenging False-Positive Inputs) ───────────────
    {
        "compound_name": "Acetaminophen",
        "smiles": "CC(=O)Nc1ccc(O)cc1",
        "target": "EGFR",
        # Simulates upstream sequence model false-positive prediction (pKd=8.1)
        "affinity_data": {"prediction": {"affinity_score": 8.1, "binding_probability": 0.89, "classification": "Strong Binder"}},
        "docking_data": {"docking": {"binding_energy": -5.2, "contacts": 4}},
        "admet_data": {"admet": {"solubility": {"logs": -1.8}}},
        "descriptors": {"mw": 151.2, "logp": 0.9, "tpsa": 49.3, "hbd": 2, "hba": 2, "rot_bonds": 1, "fsp3": 0.1},
        "is_active": False,
    },
    {
        "compound_name": "Caffeine",
        "smiles": "Cn1c(=O)c2c(ncn2C)n(C)c1=O",
        "target": "EGFR",
        "affinity_data": {"prediction": {"affinity_score": 8.1, "binding_probability": 0.89, "classification": "Strong Binder"}},
        "docking_data": {"docking": {"binding_energy": -5.1, "contacts": 3}},
        "admet_data": {"admet": {"solubility": {"logs": -0.8}}},
        "descriptors": {"mw": 194.2, "logp": -0.1, "tpsa": 61.8, "hbd": 0, "hba": 6, "rot_bonds": 0, "fsp3": 0.38},
        "is_active": False,
    },
    {
        "compound_name": "Aspirin",
        "smiles": "CC(=O)Oc1ccccc1C(=O)O",
        "target": "EGFR",
        "affinity_data": {"prediction": {"affinity_score": 8.1, "binding_probability": 0.89, "classification": "Strong Binder"}},
        "docking_data": {"docking": {"binding_energy": -5.4, "contacts": 4}},
        "admet_data": {"admet": {"solubility": {"logs": -2.2}}},
        "descriptors": {"mw": 180.2, "logp": 1.3, "tpsa": 63.6, "hbd": 1, "hba": 4, "rot_bonds": 2, "fsp3": 0.11},
        "is_active": False,
    },
    {
        "compound_name": "Atenolol",
        "smiles": "CC(C)NCC(O)COc1ccc(CC(N)=O)cc1",
        "target": "EGFR",
        "affinity_data": {"prediction": {"affinity_score": 7.3, "binding_probability": 0.79, "classification": "Moderate Binder"}},
        "docking_data": {"docking": {"binding_energy": -5.6, "contacts": 5}},
        "admet_data": {"admet": {"solubility": {"logs": -1.9}}},
        "descriptors": {"mw": 266.3, "logp": 0.2, "tpsa": 84.6, "hbd": 3, "hba": 5, "rot_bonds": 7, "fsp3": 0.36},
        "is_active": False,
    },
]


def run_comparative_benchmark() -> Dict[str, Any]:
    """Execute end-to-end multi-version comparative evaluation."""
    print("=" * 100)
    print(f"{'MOLEVIA SCIENTIFIC BENCHMARK: MIIS-1.0 vs MIIS-1.1 vs MSI vs MIIS-1.2':^100}")
    print("=" * 100)

    rows: List[Dict[str, Any]] = []

    scores_v1_0: Dict[str, List[float]] = {"actives": [], "decoys": []}
    scores_v1_1: Dict[str, List[float]] = {"actives": [], "decoys": []}
    scores_msi: Dict[str, List[float]] = {"actives": [], "decoys": []}
    scores_v1_2: Dict[str, List[float]] = {"actives": [], "decoys": []}

    print(
        f"{'Compound':<15} | {'Target':<6} | {'Type':<8} | "
        f"{'MIIS-1.0':>8} | {'MIIS-1.1':>8} | {'MSI':>7} | {'MIIS-1.2':>8} | {'Decision (1.2)':<28}"
    )
    print("-" * 100)

    for item in VALIDATION_BENCHMARK_SET:
        name = item["compound_name"]
        smiles = item["smiles"]
        target = item["target"]
        is_act = item["is_active"]
        type_str = "ACTIVE" if is_act else "DECOY"

        # 1. MIIS-1.0
        res_v1_0 = calculate_miis(
            affinity_data=item["affinity_data"],
            docking_data=item["docking_data"],
            admet_data=item["admet_data"],
            descriptors=item["descriptors"],
            target_symbol=target,
            compound_smiles=smiles,
            compound_name=name,
            version=ScoringVersion.MIIS_1_0.value,
        )

        # 2. MIIS-1.1
        res_v1_1 = calculate_miis(
            affinity_data=item["affinity_data"],
            docking_data=item["docking_data"],
            admet_data=item["admet_data"],
            descriptors=item["descriptors"],
            target_symbol=target,
            compound_smiles=smiles,
            compound_name=name,
            version=ScoringVersion.MIIS_1_1.value,
        )

        # 3. MIIS-1.2
        res_v1_2 = calculate_miis(
            affinity_data=item["affinity_data"],
            docking_data=item["docking_data"],
            admet_data=item["admet_data"],
            descriptors=item["descriptors"],
            target_symbol=target,
            compound_smiles=smiles,
            compound_name=name,
            version=ScoringVersion.MIIS_1_2.value,
        )

        s_v1_0 = res_v1_0.score
        s_v1_1 = res_v1_1.score
        s_msi = res_v1_2.specificity_score or 50.0
        s_v1_2 = res_v1_2.score
        dec_action = res_v1_2.decision.action_label if res_v1_2.decision else "N/A"

        bucket = "actives" if is_act else "decoys"
        scores_v1_0[bucket].append(s_v1_0)
        scores_v1_1[bucket].append(s_v1_1)
        scores_msi[bucket].append(s_msi)
        scores_v1_2[bucket].append(s_v1_2)

        print(
            f"{name:<15} | {target:<6} | {type_str:<8} | "
            f"{s_v1_0:>8.2f} | {s_v1_1:>8.2f} | {s_msi:>7.1f} | {s_v1_2:>8.2f} | {dec_action:<28}"
        )

    print("=" * 100)
    print(f"{'SUMMARY DISCRIMINATION METRICS':^100}")
    print("-" * 100)

    delta_v1_0 = float(np.mean(scores_v1_0["actives"])) - float(np.mean(scores_v1_0["decoys"]))
    delta_v1_1 = float(np.mean(scores_v1_1["actives"])) - float(np.mean(scores_v1_1["decoys"]))
    delta_msi = float(np.mean(scores_msi["actives"])) - float(np.mean(scores_msi["decoys"]))
    delta_v1_2 = float(np.mean(scores_v1_2["actives"])) - float(np.mean(scores_v1_2["decoys"]))

    fpr_v1_0 = (sum(1 for s in scores_v1_0["decoys"] if s >= 70.0) / len(scores_v1_0["decoys"])) * 100
    fpr_v1_1 = (sum(1 for s in scores_v1_1["decoys"] if s >= 70.0) / len(scores_v1_1["decoys"])) * 100
    fpr_v1_2 = (sum(1 for s in scores_v1_2["decoys"] if s >= 70.0) / len(scores_v1_2["decoys"])) * 100

    print(f"Methodology        | Active Mean | Decoy Mean | Active-Decoy Delta (Δ) | False-Positive Rate (>=70)")
    print("-" * 100)
    print(f"MIIS-1.0 (Additive) | {np.mean(scores_v1_0['actives']):>11.2f} | {np.mean(scores_v1_0['decoys']):>10.2f} | {delta_v1_0:>22.2f} pts | {fpr_v1_0:>24.1f}%")
    print(f"MIIS-1.1 (2-Pillar) | {np.mean(scores_v1_1['actives']):>11.2f} | {np.mean(scores_v1_1['decoys']):>10.2f} | {delta_v1_1:>22.2f} pts | {fpr_v1_1:>24.1f}%")
    print(f"MSI (CTSE Specific) | {np.mean(scores_msi['actives']):>11.2f} | {np.mean(scores_msi['decoys']):>10.2f} | {delta_msi:>22.2f} pts | N/A")
    print(f"MIIS-1.2 (Evidence) | {np.mean(scores_v1_2['actives']):>11.2f} | {np.mean(scores_v1_2['decoys']):>10.2f} | {delta_v1_2:>22.2f} pts | {fpr_v1_2:>24.1f}%")
    print("=" * 100)

    summary = {
        "miis_1_0_delta": round(delta_v1_0, 2),
        "miis_1_1_delta": round(delta_v1_1, 2),
        "msi_delta": round(delta_msi, 2),
        "miis_1_2_delta": round(delta_v1_2, 2),
        "fpr_miis_1_0": fpr_v1_0,
        "fpr_miis_1_1": fpr_v1_1,
        "fpr_miis_1_2": fpr_v1_2,
    }
    return summary


if __name__ == "__main__":
    run_comparative_benchmark()

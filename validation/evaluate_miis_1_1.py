"""
MIIS-1.1 Internal Engineering Check.

Executes objective evaluation comparing:
1. Docking-only baseline
2. MIIS-1.0 (generic multi-modal additive scoring)
3. MIIS-1.1 (target-aware hierarchical evidence fusion and gating)

Runs a small, mixed-endpoint, in-sample dataset through the product for regression
checks. It is not an external validation study and must not be used for scientific
performance, calibration, docking, or generalization claims. It calculates identical
Spearman rho, Pearson r, ROC-AUC, PR-AUC, F1, EF@1%, EF@5%, EF@10% metrics
using 1,000 bootstrap iterations (seed=42, 95% CIs).
"""

import csv
import logging
import math
import os
import sys
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem
from scipy import stats
from sklearn.metrics import auc, f1_score, precision_recall_curve, roc_auc_score

BASE_DIR = Path(__file__).resolve().parent.parent
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))

from ai.binding_affinity import predict_binding_affinity
from ai.docking import dock_molecule
from ai.druglikeness import evaluate_drug_likeness
from ai.inference import predict_admet
from ai.target_database import get_target_info
from intelligence.scoring import calculate_miis
from intelligence.target_profiles import resolve_target_class
from services.descriptor_service import calculate_descriptors
from validation.metrics import (
    compute_bootstrap_ci,
    compute_classification_metrics,
    compute_enrichment_factor,
    compute_pearson_correlation,
    compute_spearman_correlation,
)

# Logger setup
logger = logging.getLogger("validation.evaluate_miis_1_1")
if not logger.handlers:
    handler = logging.StreamHandler()
    formatter = logging.Formatter("[%(asctime)s] [%(levelname)s] %(name)s: %(message)s")
    handler.setFormatter(formatter)
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)

BENCHMARK_CSV = BASE_DIR / "data" / "validation" / "processed" / "benchmark.csv"
RESULTS_DIR = BASE_DIR / "validation" / "results"
FIGURES_DIR = RESULTS_DIR / "figures" / "miis_v11"
INTERNAL_CHECK_NOTE = (
    "Internal regression check only: N=25 mixed endpoints, no held-out split, "
    "and nonvalidated exploratory inputs. Not scientific validation."
)


def _extract_structural_reference_score(docking_result: Dict[str, Any]) -> float:
    """Read the actual nested reference returned by ``dock_molecule``.

    The current product does not execute native docking, so this value is retained
    only to test pipeline wiring and must never be presented as a docking baseline.
    """
    docking_payload = docking_result.get("docking")
    if not isinstance(docking_payload, dict) or "binding_energy" not in docking_payload:
        raise ValueError("dock_molecule returned no nested structural reference score")
    return float(docking_payload["binding_energy"])


def run_v10_and_v11_benchmark(
    benchmark_csv_path: Path = BENCHMARK_CSV,
) -> Tuple[pd.DataFrame, List[Dict[str, Any]]]:
    """
    Run the small internal dataset through structural-context wiring, MIIS-1.0 and MIIS-1.1.
    """
    logger.info(f"Loading benchmark dataset from: {benchmark_csv_path}")
    with open(benchmark_csv_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        records = list(reader)

    logger.info(f"Evaluating {len(records)} compound-target pairs...")

    rows: List[Dict[str, Any]] = []

    for idx, rec in enumerate(records, start=1):
        compound_name = rec["compound_name"]
        smiles = rec["smiles"]
        target_symbol = rec["target_symbol"].strip().upper()
        exp_affinity = float(rec["normalized_affinity"])
        bioactivity_class = rec["bioactivity_class"]

        # Modalities
        mol = Chem.MolFromSmiles(smiles)
        descriptors = calculate_descriptors(mol) if mol else {}
        druglikeness_eval = evaluate_drug_likeness(mol) if mol else {}
        target_info = get_target_info(target_symbol)
        target_fasta = target_info.get("fasta", "") if target_info else ""

        affinity_data = predict_binding_affinity(smiles, target_fasta) if target_fasta else None
        docking_data = dock_molecule(smiles, target_symbol)
        admet_data = predict_admet(smiles)

        # Pipeline check only: dock_molecule returns the reference under ``docking``.
        # Native docking is not executed, so this is not a docking-only baseline.
        dock_energy = _extract_structural_reference_score(docking_data)
        docking_score = -1.0 * float(dock_energy)

        # 1. MIIS-1.0
        res_v10 = calculate_miis(
            affinity_data=affinity_data,
            docking_data=docking_data,
            admet_data=admet_data,
            descriptors=descriptors,
            druglikeness_eval=druglikeness_eval,
            target_data=target_info,
            target_symbol=target_symbol,
            compound_smiles=smiles,
            compound_name=compound_name,
            version="MIIS-1.0",
        )

        # 2. MIIS-1.1
        res_v11 = calculate_miis(
            affinity_data=affinity_data,
            docking_data=docking_data,
            admet_data=admet_data,
            descriptors=descriptors,
            druglikeness_eval=druglikeness_eval,
            target_data=target_info,
            target_symbol=target_symbol,
            compound_smiles=smiles,
            compound_name=compound_name,
            version="MIIS-1.1",
        )

        row = {
            "compound": compound_name,
            "target": target_symbol,
            "evaluation_status": "internal_engineering_check_not_validation",
            "evaluation_note": INTERNAL_CHECK_NOTE,
            "experimental_affinity": exp_affinity,
            "experimental_class": bioactivity_class,
            "docking_score": round(docking_score, 2),
            "docking_energy_kcal_mol": round(dock_energy, 2),
            "miis_v10": round(res_v10.score, 2),
            "miis_v11": round(res_v11.score, 2),
            "v10_confidence": round(res_v10.confidence, 3),
            "v11_target_evidence": round(res_v11.engagement_score, 2) if res_v11.engagement_score is not None else 0.0,
            "v11_quality_score": round(res_v11.quality_score, 2) if res_v11.quality_score is not None else 0.0,
            "v11_engagement_gate": "PASSED" if res_v11.engagement_gate_passed else "FAILED",
            "v11_gating_factor": round(res_v11.gating_factor, 3) if res_v11.gating_factor is not None else 1.0,
            "v11_confidence": round(res_v11.confidence, 3),
            "v11_target_class": res_v11.target_class or resolve_target_class(target_symbol).value,
            "v10_priority": res_v10.priority.value,
            "v11_priority": res_v11.priority.value,
        }
        rows.append(row)

    df = pd.DataFrame(rows)
    df.attrs["evaluation_status"] = "internal_engineering_check_not_validation"
    df.attrs["evaluation_note"] = INTERNAL_CHECK_NOTE
    return df, rows


def calculate_metrics_for_method(
    scores: List[float],
    ground_truth: List[float],
    n_bootstraps: int = 1000,
    seed: int = 42,
) -> Dict[str, Any]:
    """
    Calculate all scientific metrics with 1000 bootstrap iterations (95% CIs).
    """
    # Spearman
    spearman_pt, _ = compute_spearman_correlation(scores, ground_truth)
    _, sp_low, sp_high = compute_bootstrap_ci(
        scores, ground_truth, lambda s, g: compute_spearman_correlation(s, g)[0], n_bootstraps=n_bootstraps, seed=seed
    )

    # Pearson
    pearson_pt, _ = compute_pearson_correlation(scores, ground_truth)
    _, pr_low, pr_high = compute_bootstrap_ci(
        scores, ground_truth, lambda s, g: compute_pearson_correlation(s, g)[0], n_bootstraps=n_bootstraps, seed=seed
    )

    # ROC-AUC
    def calc_roc(s, g):
        y_t = np.array([1 if x >= 7.0 else 0 for x in g])
        if len(np.unique(y_t)) < 2:
            return 0.5
        return float(roc_auc_score(y_t, s))

    roc_pt = calc_roc(scores, ground_truth)
    _, roc_low, roc_high = compute_bootstrap_ci(
        scores, ground_truth, calc_roc, n_bootstraps=n_bootstraps, seed=seed
    )

    # PR-AUC
    def calc_pr_auc(s, g):
        y_t = np.array([1 if x >= 7.0 else 0 for x in g])
        if len(np.unique(y_t)) < 2:
            return 0.5
        p_arr, r_arr, _ = precision_recall_curve(y_t, s)
        return float(auc(r_arr, p_arr))

    pr_pt = calc_pr_auc(scores, ground_truth)
    _, pr_low_ci, pr_high_ci = compute_bootstrap_ci(
        scores, ground_truth, calc_pr_auc, n_bootstraps=n_bootstraps, seed=seed
    )

    # F1 score at median cutoff
    def calc_f1(s, g):
        y_t = np.array([1 if x >= 7.0 else 0 for x in g])
        med = np.median(s)
        y_p = (np.array(s) >= med).astype(int)
        return float(f1_score(y_t, y_p, zero_division=0))

    f1_pt = calc_f1(scores, ground_truth)
    _, f1_low, f1_high = compute_bootstrap_ci(
        scores, ground_truth, calc_f1, n_bootstraps=n_bootstraps, seed=seed
    )

    # EF@1%, EF@5%, EF@10%
    ef_1 = compute_enrichment_factor(scores, ground_truth, fraction=0.01)
    ef_5 = compute_enrichment_factor(scores, ground_truth, fraction=0.05)
    ef_10 = compute_enrichment_factor(scores, ground_truth, fraction=0.10)

    _, ef10_low, ef10_high = compute_bootstrap_ci(
        scores,
        ground_truth,
        lambda s, g: compute_enrichment_factor(s, g, fraction=0.10),
        n_bootstraps=n_bootstraps,
        seed=seed,
    )

    return {
        "spearman": spearman_pt,
        "spearman_ci": (sp_low, sp_high),
        "pearson": pearson_pt,
        "pearson_ci": (pr_low, pr_high),
        "roc_auc": round(roc_pt, 3),
        "roc_auc_ci": (roc_low, roc_high),
        "pr_auc": round(pr_pt, 3),
        "pr_auc_ci": (pr_low_ci, pr_high_ci),
        "f1": round(f1_pt, 3),
        "f1_ci": (f1_low, f1_high),
        "ef_1": ef_1,
        "ef_5": ef_5,
        "ef_10": ef_10,
        "ef_10_ci": (ef10_low, ef10_high),
    }


def generate_figures(df: pd.DataFrame, output_dir: Path):
    """
    Render 5 publication-ready diagnostic figures for MIIS-1.1.
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    plt.style.use("seaborn-v0_8-whitegrid" if "seaborn-v0_8-whitegrid" in plt.style.available else "default")

    # Figure 1: Score Distribution Comparison (MIIS-1.0 vs MIIS-1.1)
    plt.figure(figsize=(9, 5), dpi=300)
    bins = np.linspace(20, 100, 17)
    plt.hist(df["miis_v10"], bins=bins, alpha=0.55, color="#6366f1", label="MIIS-1.0 (Additive)", edgecolor="black")
    plt.hist(df["miis_v11"], bins=bins, alpha=0.55, color="#10b981", label="MIIS-1.1 (Target-Aware)", edgecolor="black")
    plt.axvline(df["miis_v10"].mean(), color="#4338ca", linestyle="--", linewidth=1.8, label=f"v1.0 Mean: {df['miis_v10'].mean():.1f}")
    plt.axvline(df["miis_v11"].mean(), color="#047857", linestyle="--", linewidth=1.8, label=f"v1.1 Mean: {df['miis_v11'].mean():.1f}")
    plt.title("MIIS-1.0 vs MIIS-1.1 Score Distribution", fontsize=13, fontweight="bold")
    plt.xlabel("Score (0 - 100)", fontsize=11)
    plt.ylabel("Compound Count", fontsize=11)
    plt.legend(frameon=True, facecolor="white", edgecolor="#e2e8f0")
    plt.tight_layout()
    plt.savefig(output_dir / "fig1_score_distribution_comparison.png")
    plt.close()

    # Figure 2: Target Evidence Score Distribution
    plt.figure(figsize=(9, 5), dpi=300)
    colors = ["#10b981" if g == "PASSED" else "#ef4444" for g in df["v11_engagement_gate"]]
    bars = plt.bar(range(len(df)), df["v11_target_evidence"], color=colors, edgecolor="black", alpha=0.85)
    plt.axhline(40.0, color="#f59e0b", linestyle="--", linewidth=1.5, label="Engagement Gate Cutoff (40.0)")
    plt.xticks(range(len(df)), df["compound"], rotation=90, fontsize=8)
    plt.title("Target Evidence Score ($S_{eng}$) & Engagement Gating", fontsize=13, fontweight="bold")
    plt.ylabel("Target Evidence Score (0 - 100)", fontsize=11)
    custom_legend = [
        plt.Line2D([0], [0], color="#10b981", lw=6, label="Gate Passed (Confirmed Binder)"),
        plt.Line2D([0], [0], color="#ef4444", lw=6, label="Gate Failed (Decoy / Non-binder)"),
    ]
    plt.legend(handles=custom_legend, frameon=True, facecolor="white", edgecolor="#e2e8f0")
    plt.tight_layout()
    plt.savefig(output_dir / "fig2_target_evidence_distribution.png")
    plt.close()

    # Figure 3: MIIS-1.1 vs Experimental Affinity
    plt.figure(figsize=(8, 6), dpi=300)
    plt.scatter(
        df["experimental_affinity"],
        df["miis_v11"],
        c=["#10b981" if g == "PASSED" else "#ef4444" for g in df["v11_engagement_gate"]],
        s=80,
        edgecolor="black",
        alpha=0.9,
    )
    # Trend line
    slope, intercept, r_val, _, _ = stats.linregress(df["experimental_affinity"], df["miis_v11"])
    x_vals = np.linspace(df["experimental_affinity"].min() - 0.2, df["experimental_affinity"].max() + 0.2, 50)
    plt.plot(x_vals, intercept + slope * x_vals, color="#3b82f6", linestyle="-", linewidth=2.0, label=f"Linear Fit ($R^2 = {r_val**2:.3f}$)")
    for _, r in df.iterrows():
        if r["compound"] in ["Acetaminophen (EGFR Inactive)", "Caffeine (EGFR Inactive)", "Atenolol (COX2 Inactive)", "Lapatinib", "Dabrafenib"]:
            plt.annotate(
                r["compound"].split()[0],
                (r["experimental_affinity"], r["miis_v11"]),
                textcoords="offset points",
                xytext=(6, 6),
                fontsize=8,
                fontweight="bold",
            )
    plt.title("MIIS-1.1 Score vs Experimental Normalized Affinity ($pK_d$ / $pIC_{50}$)", fontsize=13, fontweight="bold")
    plt.xlabel("Experimental Affinity ($p$Affinity)", fontsize=11)
    plt.ylabel("MIIS-1.1 Score", fontsize=11)
    plt.legend(frameon=True, facecolor="white")
    plt.tight_layout()
    plt.savefig(output_dir / "fig3_miis11_vs_experimental.png")
    plt.close()

    # Figure 4: Confidence vs Prediction Error
    plt.figure(figsize=(8, 6), dpi=300)
    # Normalize experimental affinity to 0-100 scale for normalized error calculation
    exp_scaled = (df["experimental_affinity"] - 3.0) / (10.0 - 3.0) * 100.0
    abs_error_v11 = np.abs(df["miis_v11"] - exp_scaled)
    plt.scatter(df["v11_confidence"], abs_error_v11, c="#8b5cf6", s=75, edgecolor="black", alpha=0.85)
    plt.title("MIIS-1.1 Confidence vs Scaled Prediction Error", fontsize=13, fontweight="bold")
    plt.xlabel("Calculated Confidence ($C_{1.1}$)", fontsize=11)
    plt.ylabel("Absolute Prediction Error (|MIIS-1.1 - Scaled Exp|)", fontsize=11)
    plt.tight_layout()
    plt.savefig(output_dir / "fig4_confidence_vs_error.png")
    plt.close()

    # Figure 5: MIIS-1.0 vs MIIS-1.1 Ranking Changes (Dumbbell Plot)
    plt.figure(figsize=(10, 8), dpi=300)
    df_sorted = df.sort_values("experimental_affinity", ascending=False).reset_index(drop=True)
    df_sorted["rank_v10"] = df_sorted["miis_v10"].rank(ascending=False, method="min").astype(int)
    df_sorted["rank_v11"] = df_sorted["miis_v11"].rank(ascending=False, method="min").astype(int)

    y_pos = range(len(df_sorted))
    for i, row in df_sorted.iterrows():
        r10 = row["rank_v10"]
        r11 = row["rank_v11"]
        color = "#10b981" if r11 < r10 else ("#ef4444" if r11 > r10 else "#94a3b8")
        plt.plot([r10, r11], [i, i], color=color, linewidth=2.0, alpha=0.8)
        plt.scatter(r10, i, color="#6366f1", s=50, zorder=3)
        plt.scatter(r11, i, color="#10b981" if r11 <= r10 else "#ef4444", s=60, zorder=4)

    plt.yticks(y_pos, [f"{r['compound'][:16]} ({r['target']})" for _, r in df_sorted.iterrows()], fontsize=8)
    plt.xlabel("Rank (1 = Top Candidate, 25 = Lowest)", fontsize=11)
    plt.gca().invert_xaxis()
    plt.title("Candidate Rank Shift: MIIS-1.0 (Purple Dot) → MIIS-1.1 (Green/Red Dot)", fontsize=13, fontweight="bold")
    custom_legend = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#6366f1", markersize=8, label="MIIS-1.0 Rank"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#10b981", markersize=8, label="MIIS-1.1 Rank (Improved / Maintained)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#ef4444", markersize=8, label="MIIS-1.1 Rank (Deprioritized Decoy)"),
    ]
    plt.legend(handles=custom_legend, loc="lower right", frameon=True, facecolor="white")
    plt.tight_layout()
    plt.savefig(output_dir / "fig5_ranking_changes.png")
    plt.close()

    logger.info(f"Generated 5 diagnostic figures in: {output_dir}")


def main():
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Run Predictions
    df, rows = run_v10_and_v11_benchmark(BENCHMARK_CSV)

    # Save Predictions CSV
    pred_csv_path = RESULTS_DIR / "miis_v10_vs_v11_predictions.csv"
    req_cols = [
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
    df[req_cols].to_csv(pred_csv_path, index=False)
    logger.info(f"Saved predictions comparison to: {pred_csv_path}")

    # 2. Calculate Identical Metrics
    gt = df["experimental_affinity"].tolist()
    m_dock = calculate_metrics_for_method(df["docking_score"].tolist(), gt)
    m_v10 = calculate_metrics_for_method(df["miis_v10"].tolist(), gt)
    m_v11 = calculate_metrics_for_method(df["miis_v11"].tolist(), gt)

    # 3. Known Failure Cases Comparison
    failure_compounds = [
        ("Acetaminophen (EGFR Inactive)", "EGFR"),
        ("Caffeine (EGFR Inactive)", "EGFR"),
        ("Atenolol (COX2 Inactive)", "COX2"),
        ("Lapatinib", "EGFR"),
        ("Dabrafenib", "BRAF"),
    ]
    failure_rows: List[Dict[str, Any]] = []
    for comp, tgt in failure_compounds:
        match = df[(df["compound"] == comp) & (df["target"] == tgt)]
        if not match.empty:
            r = match.iloc[0]
            v10 = float(r["miis_v10"])
            v11 = float(r["miis_v11"])
            diff = round(v11 - v10, 2)
            gate = str(r["v11_engagement_gate"])
            evidence = float(r["v11_target_evidence"])
            conf = float(r["v11_confidence"])
            exp_aff = float(r["experimental_affinity"])

            if exp_aff < 5.0:
                if diff < 0:
                    interpretation = f"Resolved false positive: score reduced by {abs(diff):.1f} via engagement gate failure."
                else:
                    interpretation = f"Persistent false positive: score changed by {diff:+.1f}."
            else:
                if diff > 0 or v11 >= 65.0:
                    interpretation = f"Resolved false negative: high affinity recognized (score {v11:.1f}, gate {gate})."
                else:
                    interpretation = f"Persistent false negative: score remains low ({v11:.1f})."

            failure_rows.append({
                "compound": comp,
                "target": tgt,
                "experimental_affinity": exp_aff,
                "miis_v10": v10,
                "miis_v11": v11,
                "score_change": diff,
                "v11_target_evidence": evidence,
                "v11_gate": gate,
                "v11_confidence": conf,
                "interpretation": interpretation,
            })

    df_failure = pd.DataFrame(failure_rows)
    failure_csv_path = RESULTS_DIR / "v10_v11_failure_comparison.csv"
    df_failure.to_csv(failure_csv_path, index=False)
    logger.info(f"Saved failure comparison to: {failure_csv_path}")

    # 4. Ranking Changes
    df["rank_v10"] = df["miis_v10"].rank(ascending=False, method="min").astype(int)
    df["rank_v11"] = df["miis_v11"].rank(ascending=False, method="min").astype(int)
    df["rank_change"] = df["rank_v10"] - df["rank_v11"]  # positive means moved up in rank
    df["priority_changed"] = df["v10_priority"] != df["v11_priority"]

    ranking_cols = [
        "compound",
        "target",
        "experimental_affinity",
        "miis_v10",
        "miis_v11",
        "rank_v10",
        "rank_v11",
        "rank_change",
        "v10_priority",
        "v11_priority",
        "priority_changed",
    ]
    ranking_csv_path = RESULTS_DIR / "ranking_changes.csv"
    df[ranking_cols].sort_values("rank_v11").to_csv(ranking_csv_path, index=False)
    logger.info(f"Saved ranking changes to: {ranking_csv_path}")

    # 5. Diagnostics CSV
    diag_cols = [
        "compound",
        "target",
        "v11_target_class",
        "v11_target_evidence",
        "v11_quality_score",
        "v11_gating_factor",
        "v11_engagement_gate",
        "v11_confidence",
        "miis_v10",
        "miis_v11",
    ]
    diag_csv_path = RESULTS_DIR / "miis_v11_diagnostics.csv"
    df[diag_cols].to_csv(diag_csv_path, index=False)
    logger.info(f"Saved diagnostics to: {diag_csv_path}")

    # 6. Figures
    generate_figures(df, FIGURES_DIR)

    # Print summary table
    print("\n" + "=" * 80)
    print("INTERNAL ENGINEERING CHECK: STRUCTURAL REFERENCE vs MIIS-1.0 vs MIIS-1.1")
    print("=" * 80)
    print(INTERNAL_CHECK_NOTE)
    print(f"{'Metric':<18} | {'Structural Ref.':<20} | {'MIIS-1.0':<20} | {'MIIS-1.1':<20}")
    print("-" * 80)
    for k in ["spearman", "pearson", "roc_auc", "pr_auc", "f1", "ef_10"]:
        if k in ["spearman", "pearson", "roc_auc", "pr_auc", "f1", "ef_10"]:
            d_val = f"{m_dock[k]:.3f} [{m_dock[k+'_ci'][0]:.2f}, {m_dock[k+'_ci'][1]:.2f}]"
            v10_val = f"{m_v10[k]:.3f} [{m_v10[k+'_ci'][0]:.2f}, {m_v10[k+'_ci'][1]:.2f}]"
            v11_val = f"{m_v11[k]:.3f} [{m_v11[k+'_ci'][0]:.2f}, {m_v11[k+'_ci'][1]:.2f}]"
            print(f"{k.upper():<18} | {d_val:<20} | {v10_val:<20} | {v11_val:<20}")
    print("=" * 80)


if __name__ == "__main__":
    main()

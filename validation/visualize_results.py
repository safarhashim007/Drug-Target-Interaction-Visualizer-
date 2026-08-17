"""
Publication-Quality Visualization Suite for MIIS-1.0 Benchmark Evaluation.

Generates 8 standalone matplotlib plots visualizing correlation, rank distributions,
early enrichment curves, baseline comparisons, ablation impact, and error modes.
Saves all figures to validation/results/figures/.
"""

import csv
import json
import logging
import os
import sys
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")  # Non-interactive backend
import matplotlib.pyplot as plt
import numpy as np

BASE_DIR = Path(__file__).resolve().parent.parent
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))

# Configure logger
logger = logging.getLogger("validation.visualize_results")
if not logger.handlers:
    handler = logging.StreamHandler()
    formatter = logging.Formatter("[%(asctime)s] [%(levelname)s] %(name)s: %(message)s")
    handler.setFormatter(formatter)
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)

RESULTS_DIR = BASE_DIR / "validation" / "results"
FIGURES_DIR = RESULTS_DIR / "figures"
PREDICTIONS_CSV = RESULTS_DIR / "predictions.csv"
BASELINES_CSV = RESULTS_DIR / "baselines.csv"
ABLATION_CSV = RESULTS_DIR / "ablation.csv"
CONFIDENCE_CSV = RESULTS_DIR / "confidence_analysis.csv"

# Styling constants
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.size"] = 10
plt.rcParams["axes.linewidth"] = 1.0
plt.rcParams["grid.alpha"] = 0.3
plt.rcParams["grid.linestyle"] = "--"

EMERALD = "#059669"
TEAL = "#0d9488"
BLUE = "#2563eb"
RED = "#dc2626"
GRAY = "#4b5563"
LIGHT_BG = "#f9fafb"


def load_data():
    with open(PREDICTIONS_CSV, "r", encoding="utf-8") as f:
        predictions = list(csv.DictReader(f))
    with open(BASELINES_CSV, "r", encoding="utf-8") as f:
        baselines = list(csv.DictReader(f))
    with open(ABLATION_CSV, "r", encoding="utf-8") as f:
        ablations = list(csv.DictReader(f))
    with open(CONFIDENCE_CSV, "r", encoding="utf-8") as f:
        confidence = list(csv.DictReader(f))
    return predictions, baselines, ablations, confidence


def plot_01_miis_vs_experimental(predictions: List[Dict[str, Any]]):
    """Plot 1: MIIS Score vs Experimental pAffinity."""
    fig, ax = plt.subplots(figsize=(7, 5), dpi=300)
    fig.patch.set_facecolor("white")
    ax.set_facecolor(LIGHT_BG)

    x = [float(p["experimental_affinity"]) for p in predictions]
    y = [float(p["miis_score"]) for p in predictions]
    labels = [p["compound_name"].split(" ")[0] for p in predictions]

    # Scatter by bioactivity class
    for p in predictions:
        exp = float(p["experimental_affinity"])
        score = float(p["miis_score"])
        cls = p["bioactivity_class"]
        color = EMERALD if cls == "Active" else (BLUE if cls == "Moderate" else RED)
        ax.scatter(exp, score, color=color, s=70, edgecolors="white", linewidth=0.8, alpha=0.9, zorder=4)

    # Linear trendline
    m, b = np.polyfit(x, y, 1)
    x_line = np.linspace(min(x) - 0.5, max(x) + 0.5, 100)
    ax.plot(x_line, m * x_line + b, color=GRAY, linestyle="--", linewidth=1.5, label=f"Trendline (slope={m:.2f})", zorder=3)

    # Label key drugs
    for i in range(0, len(predictions), 3):
        ax.annotate(
            labels[i],
            (x[i], y[i]),
            textcoords="offset points",
            xytext=(0, 6),
            ha="center",
            fontsize=7.5,
            color="#1f2937",
        )

    ax.set_xlabel("Experimental Affinity (pAffinity = -log10 M)", fontweight="bold")
    ax.set_ylabel("MIIS-1.0 Candidate Score (0–100)", fontweight="bold")
    ax.set_title("MIIS-1.0 Score vs. Experimental Binding Affinity", fontsize=12, fontweight="bold", pad=12)
    ax.grid(True)
    ax.legend(loc="lower right", framealpha=0.9)
    plt.tight_layout()

    out_path = FIGURES_DIR / "01_miis_vs_experimental_affinity.png"
    plt.savefig(out_path)
    plt.close()
    logger.info(f"Saved: {out_path}")


def plot_02_predicted_affinity_vs_experimental(predictions: List[Dict[str, Any]]):
    """Plot 2: Predicted pKd vs Experimental pAffinity."""
    fig, ax = plt.subplots(figsize=(7, 5), dpi=300)
    fig.patch.set_facecolor("white")
    ax.set_facecolor(LIGHT_BG)

    valid = [p for p in predictions if p["predicted_pkd"]]
    x = [float(p["experimental_affinity"]) for p in valid]
    y = [float(p["predicted_pkd"]) for p in valid]

    ax.scatter(x, y, color=BLUE, s=75, edgecolors="white", linewidth=0.8, alpha=0.85, zorder=4)

    # Diagonal unity line
    diag = np.linspace(3.0, 10.0, 100)
    ax.plot(diag, diag, color="#9ca3af", linestyle=":", linewidth=1.5, label="Unity (y = x)")

    ax.set_xlabel("Experimental Bioactivity (pAffinity)", fontweight="bold")
    ax.set_ylabel("Predicted Sequence Binding Affinity (pKd)", fontweight="bold")
    ax.set_title("Molevia Predicted Sequence Affinity vs. Experimental Ground Truth", fontsize=12, fontweight="bold", pad=12)
    ax.grid(True)
    ax.legend(loc="upper left")
    plt.tight_layout()

    out_path = FIGURES_DIR / "02_predicted_affinity_vs_experimental_affinity.png"
    plt.savefig(out_path)
    plt.close()
    logger.info(f"Saved: {out_path}")


def plot_03_miis_ranking_distribution(predictions: List[Dict[str, Any]]):
    """Plot 3: MIIS Ranking Distribution across Bioactivity Classes."""
    fig, ax = plt.subplots(figsize=(7, 5), dpi=300)
    fig.patch.set_facecolor("white")
    ax.set_facecolor(LIGHT_BG)

    active_scores = [float(p["miis_score"]) for p in predictions if p["bioactivity_class"] == "Active"]
    mod_scores = [float(p["miis_score"]) for p in predictions if p["bioactivity_class"] == "Moderate"]
    inact_scores = [float(p["miis_score"]) for p in predictions if p["bioactivity_class"] == "Inactive"]

    data = [active_scores, mod_scores, inact_scores]
    labels = [f"Actives\n(N={len(active_scores)})", f"Moderates\n(N={len(mod_scores)})", f"Inactives\n(N={len(inact_scores)})"]

    box = ax.boxplot(data, tick_labels=labels, patch_artist=True, widths=0.5)
    colors = [EMERALD, BLUE, RED]
    for patch, color in zip(box["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.6)

    for median in box["medians"]:
        median.set(color="black", linewidth=1.5)

    ax.set_ylabel("MIIS-1.0 Score (0–100)", fontweight="bold")
    ax.set_title("MIIS-1.0 Score Distribution by Pharmacological Class", fontsize=12, fontweight="bold", pad=12)
    ax.grid(True)
    plt.tight_layout()

    out_path = FIGURES_DIR / "03_miis_ranking_distribution.png"
    plt.savefig(out_path)
    plt.close()
    logger.info(f"Saved: {out_path}")


def plot_04_top_k_enrichment(predictions: List[Dict[str, Any]]):
    """Plot 4: Enrichment Factor curve across selection fractions."""
    fig, ax = plt.subplots(figsize=(7, 5), dpi=300)
    fig.patch.set_facecolor("white")
    ax.set_facecolor(LIGHT_BG)

    fractions = [0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.75, 1.00]
    scores = [float(p["miis_score"]) for p in predictions]
    exp = [float(p["experimental_affinity"]) for p in predictions]

    from validation.metrics import compute_enrichment_factor
    efs = [compute_enrichment_factor(scores, exp, fraction=f, active_threshold=7.0) for f in fractions]
    pcts = [f * 100 for f in fractions]

    ax.plot(pcts, efs, marker="o", color=EMERALD, linewidth=2.2, markersize=6, label="MIIS-1.0 Enrichment")
    ax.axhline(1.0, color="#9ca3af", linestyle="--", label="Random Selection (EF = 1.0)")

    ax.set_xlabel("Top Candidate Selection Percentage (%)", fontweight="bold")
    ax.set_ylabel("Enrichment Factor (EF)", fontweight="bold")
    ax.set_title("Early Hit Enrichment Factor vs. Selection Percentage", fontsize=12, fontweight="bold", pad=12)
    ax.grid(True)
    ax.legend(loc="upper right")
    plt.tight_layout()

    out_path = FIGURES_DIR / "04_top_k_enrichment.png"
    plt.savefig(out_path)
    plt.close()
    logger.info(f"Saved: {out_path}")


def plot_05_baselines_comparison(baselines: List[Dict[str, Any]]):
    """Plot 5: MIIS vs Baselines Comparison Bar Chart."""
    fig, ax = plt.subplots(figsize=(8, 5), dpi=300)
    fig.patch.set_facecolor("white")
    ax.set_facecolor(LIGHT_BG)

    names = [b["Method"] for b in baselines]
    rhos = [float(b["Spearman_rho"]) for b in baselines]
    rocs = [float(b["ROC_AUC"]) if b["ROC_AUC"] != "" else 0.5 for b in baselines]

    x = np.arange(len(names))
    width = 0.35

    ax.bar(x - width / 2, rhos, width, label="Spearman rho", color=BLUE, alpha=0.85)
    ax.bar(x + width / 2, rocs, width, label="ROC-AUC", color=EMERALD, alpha=0.85)

    ax.set_xticks(x)
    ax.set_xticklabels(names, rotation=25, ha="right", fontsize=8.5)
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_ylabel("Metric Score", fontweight="bold")
    ax.set_title("MIIS-1.0 vs. Single-Modality and Arithmetic Baselines", fontsize=12, fontweight="bold", pad=12)
    ax.grid(True)
    ax.legend(loc="upper right")
    plt.tight_layout()

    out_path = FIGURES_DIR / "05_miis_vs_baselines.png"
    plt.savefig(out_path)
    plt.close()
    logger.info(f"Saved: {out_path}")


def plot_06_ablation_comparison(ablations: List[Dict[str, Any]]):
    """Plot 6: Component Ablation Study Comparison."""
    fig, ax = plt.subplots(figsize=(8, 5), dpi=300)
    fig.patch.set_facecolor("white")
    ax.set_facecolor(LIGHT_BG)

    names = [a["Ablation_Variant"] for a in ablations]
    rhos = [float(a["Spearman_rho"]) for a in ablations]
    rocs = [float(a["ROC_AUC"]) if a["ROC_AUC"] != "" else 0.5 for a in ablations]

    y = np.arange(len(names))
    height = 0.35

    ax.barh(y - height / 2, rhos, height, label="Spearman rho", color=TEAL, alpha=0.85)
    ax.barh(y + height / 2, rocs, height, label="ROC-AUC", color="#6366f1", alpha=0.85)

    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=8.5)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("Metric Value", fontweight="bold")
    ax.set_title("MIIS Component Ablation Study", fontsize=12, fontweight="bold", pad=12)
    ax.grid(True)
    ax.legend(loc="lower right")
    plt.tight_layout()

    out_path = FIGURES_DIR / "06_ablation_comparison.png"
    plt.savefig(out_path)
    plt.close()
    logger.info(f"Saved: {out_path}")


def plot_07_confidence_vs_error(confidence: List[Dict[str, Any]]):
    """Plot 7: Confidence Tier vs Prediction Error."""
    fig, ax = plt.subplots(figsize=(7, 5), dpi=300)
    fig.patch.set_facecolor("white")
    ax.set_facecolor(LIGHT_BG)

    bins = [c["Confidence_Bin"] for c in confidence]
    counts = [int(c["Compound_Count"]) for c in confidence]
    maes = [float(c["Mean_Absolute_Error_Pts"]) if c["Mean_Absolute_Error_Pts"] != "" else 0.0 for c in confidence]

    x = np.arange(len(bins))
    width = 0.4

    ax.bar(x, maes, width, color="#f59e0b", alpha=0.85, label="MAE (Points / 100)")
    for i, count in enumerate(counts):
        ax.text(i, maes[i] + 0.5, f"N={count}", ha="center", fontsize=8, fontweight="bold")

    ax.set_xticks(x)
    ax.set_xticklabels(bins, fontsize=9)
    ax.set_xlabel("Evidentiary Confidence Stratum", fontweight="bold")
    ax.set_ylabel("Mean Absolute Error (Points)", fontweight="bold")
    ax.set_title("Prediction Error vs. Evidentiary Confidence Stratification", fontsize=12, fontweight="bold", pad=12)
    ax.grid(True)
    ax.legend(loc="upper right")
    plt.tight_layout()

    out_path = FIGURES_DIR / "07_confidence_vs_prediction_error.png"
    plt.savefig(out_path)
    plt.close()
    logger.info(f"Saved: {out_path}")


def plot_08_experimental_affinity_distribution(predictions: List[Dict[str, Any]]):
    """Plot 8: Ground-Truth Experimental Affinity Histogram."""
    fig, ax = plt.subplots(figsize=(7, 5), dpi=300)
    fig.patch.set_facecolor("white")
    ax.set_facecolor(LIGHT_BG)

    x = [float(p["experimental_affinity"]) for p in predictions]

    ax.hist(x, bins=8, color=TEAL, edgecolor="white", linewidth=1.0, alpha=0.85)
    ax.axvline(7.0, color=EMERALD, linestyle="--", linewidth=1.5, label="Active Threshold (pAffinity >= 7.0)")
    ax.axvline(5.0, color=RED, linestyle="--", linewidth=1.5, label="Inactive Threshold (pAffinity < 5.0)")

    ax.set_xlabel("Experimental Bioactivity (pAffinity)", fontweight="bold")
    ax.set_ylabel("Number of Compounds", fontweight="bold")
    ax.set_title("Ground-Truth Experimental Bioactivity Distribution in Benchmark", fontsize=12, fontweight="bold", pad=12)
    ax.grid(True)
    ax.legend(loc="upper left")
    plt.tight_layout()

    out_path = FIGURES_DIR / "08_experimental_affinity_distribution.png"
    plt.savefig(out_path)
    plt.close()
    logger.info(f"Saved: {out_path}")


def generate_all_figures():
    """Generate and save all 8 validation figures."""
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    logger.info(f"Generating 8 validation figures in: {FIGURES_DIR}")

    predictions, baselines, ablations, confidence = load_data()

    plot_01_miis_vs_experimental(predictions)
    plot_02_predicted_affinity_vs_experimental(predictions)
    plot_03_miis_ranking_distribution(predictions)
    plot_04_top_k_enrichment(predictions)
    plot_05_baselines_comparison(baselines)
    plot_06_ablation_comparison(ablations)
    plot_07_confidence_vs_error(confidence)
    plot_08_experimental_affinity_distribution(predictions)

    logger.info("All 8 publication-quality figures successfully created.")


if __name__ == "__main__":
    generate_all_figures()

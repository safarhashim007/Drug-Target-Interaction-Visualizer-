"""
Statistical evaluation metrics for the MIIS-1.0 Validation Framework.

Implements rank correlation (Spearman, Pearson), classification metrics (ROC-AUC, PR-AUC,
Precision, Recall, F1), early enrichment factors (EF@1%, EF@5%, EF@10%, EF@20%),
and non-parametric bootstrap confidence interval estimation.
"""

import math
from typing import Any, Callable, Dict, List, Optional, Tuple

import numpy as np
from scipy import stats
from sklearn.metrics import (
    auc,
    f1_score,
    precision_recall_curve,
    precision_score,
    recall_score,
    roc_auc_score,
)


def compute_spearman_correlation(
    predictions: List[float], ground_truth: List[float]
) -> Tuple[float, float]:
    """
    Compute Spearman's rank correlation coefficient (rho) and two-sided p-value.
    """
    if len(predictions) < 3 or len(ground_truth) < 3:
        return 0.0, 1.0
    # Preserve the legacy neutral result for mathematically undefined constant inputs.
    if len(predictions) == len(ground_truth) and (
        np.all(np.asarray(predictions) == predictions[0])
        or np.all(np.asarray(ground_truth) == ground_truth[0])
    ):
        return 0.0, 1.0
    res = stats.spearmanr(predictions, ground_truth)
    rho = float(res.statistic) if not math.isnan(res.statistic) else 0.0
    pval = float(res.pvalue) if not math.isnan(res.pvalue) else 1.0
    return round(rho, 4), pval


def compute_pearson_correlation(
    predictions: List[float], ground_truth: List[float]
) -> Tuple[float, float]:
    """
    Compute Pearson linear correlation coefficient (r) and p-value.
    """
    if len(predictions) < 3 or len(ground_truth) < 3:
        return 0.0, 1.0
    # Preserve the legacy neutral result for mathematically undefined constant inputs.
    if len(predictions) == len(ground_truth) and (
        np.all(np.asarray(predictions) == predictions[0])
        or np.all(np.asarray(ground_truth) == ground_truth[0])
    ):
        return 0.0, 1.0
    res = stats.pearsonr(predictions, ground_truth)
    r = float(res.statistic) if not math.isnan(res.statistic) else 0.0
    pval = float(res.pvalue) if not math.isnan(res.pvalue) else 1.0
    return round(r, 4), pval


def compute_enrichment_factor(
    scores: List[float],
    ground_truth: List[float],
    fraction: float = 0.10,
    active_threshold: float = 7.0,
) -> float:
    """
    Compute Enrichment Factor (EF@x%) at a defined selection fraction.

    EF@x% = (Actives in Top x% / Total in Top x%) / (Total Actives / Total Dataset)
    """
    n_total = len(scores)
    if n_total == 0:
        return 0.0

    # Binary active labels
    is_active = [1 if val >= active_threshold else 0 for val in ground_truth]
    n_actives_total = sum(is_active)
    if n_actives_total == 0 or n_actives_total == n_total:
        return 1.0

    k = max(1, int(math.ceil(n_total * fraction)))

    # Sort descending by score
    paired = sorted(zip(scores, is_active), key=lambda p: p[0], reverse=True)
    top_k = paired[:k]
    actives_in_top_k = sum(p[1] for p in top_k)

    precision_top_k = actives_in_top_k / k
    overall_prevalence = n_actives_total / n_total

    ef = precision_top_k / overall_prevalence
    return round(ef, 3)


def compute_classification_metrics(
    scores: List[float],
    ground_truth: List[float],
    active_threshold: float = 7.0,
    score_threshold_percentile: float = 50.0,
) -> Dict[str, Optional[float]]:
    """
    Compute classification performance metrics: ROC-AUC, PR-AUC, Precision, Recall, F1.
    """
    n_total = len(scores)
    if n_total < 3:
        return {
            "roc_auc": None,
            "pr_auc": None,
            "precision": None,
            "recall": None,
            "f1": None,
        }

    y_true = np.array([1 if val >= active_threshold else 0 for val in ground_truth])
    y_scores = np.array(scores)

    # Check class diversity
    n_pos = np.sum(y_true == 1)
    n_neg = np.sum(y_true == 0)

    if n_pos == 0 or n_neg == 0:
        return {
            "roc_auc": None,
            "pr_auc": None,
            "precision": None,
            "recall": None,
            "f1": None,
        }

    # ROC-AUC
    try:
        roc_auc = float(roc_auc_score(y_true, y_scores))
    except Exception:
        roc_auc = None

    # PR-AUC
    try:
        precision_arr, recall_arr, _ = precision_recall_curve(y_true, y_scores)
        pr_auc = float(auc(recall_arr, precision_arr))
    except Exception:
        pr_auc = None

    # Binary thresholding at specified score percentile (or median)
    cutoff = np.percentile(y_scores, score_threshold_percentile)
    y_pred = (y_scores >= cutoff).astype(int)

    precision = float(precision_score(y_true, y_pred, zero_division=0))
    recall = float(recall_score(y_true, y_pred, zero_division=0))
    f1 = float(f1_score(y_true, y_pred, zero_division=0))

    return {
        "roc_auc": round(roc_auc, 3) if roc_auc is not None else None,
        "pr_auc": round(pr_auc, 3) if pr_auc is not None else None,
        "precision": round(precision, 3),
        "recall": round(recall, 3),
        "f1": round(f1, 3),
    }


def compute_bootstrap_ci(
    scores: List[float],
    ground_truth: List[float],
    metric_fn: Callable[[List[float], List[float]], float],
    n_bootstraps: int = 1000,
    confidence_level: float = 0.95,
    seed: int = 42,
) -> Tuple[float, float, float]:
    """
    Calculate non-parametric bootstrap point estimate and (lower, upper) confidence interval.
    """
    rng = np.random.default_rng(seed)
    n = len(scores)
    if n < 3:
        pt = metric_fn(scores, ground_truth)
        return pt, pt, pt

    point_estimate = metric_fn(scores, ground_truth)
    boot_stats = []

    indices = np.arange(n)
    for _ in range(n_bootstraps):
        boot_idx = rng.choice(indices, size=n, replace=True)
        boot_scores = [scores[i] for i in boot_idx]
        boot_truth = [ground_truth[i] for i in boot_idx]
        val = metric_fn(boot_scores, boot_truth)
        if val is not None and not math.isnan(val):
            boot_stats.append(val)

    if not boot_stats:
        return point_estimate, point_estimate, point_estimate

    alpha = (1.0 - confidence_level) / 2.0
    lower = float(np.percentile(boot_stats, alpha * 100.0))
    upper = float(np.percentile(boot_stats, (1.0 - alpha) * 100.0))

    return round(point_estimate, 3), round(lower, 3), round(upper, 3)

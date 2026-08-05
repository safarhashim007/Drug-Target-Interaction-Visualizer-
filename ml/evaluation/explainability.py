"""
Explainability & Feature Attribution Engine.

Computes Gini feature importance and descriptor contribution ranks for predictions.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional

import numpy as np


class ExplainabilityEngine:
    """
    Extracts feature attributions and feature importance rankings from trained ML models.
    """

    @staticmethod
    def explain_prediction(
        model: Any,
        feature_vector: np.ndarray,
        feature_names: Optional[List[str]] = None,
        top_n: int = 5,
    ) -> Dict[str, Any]:
        """
        Explain a prediction by identifying top contributing descriptors via Gini importance.
        """
        feats = feature_vector.flatten()
        explanation: Dict[str, Any] = {
            "top_features": [],
            "explanation_method": "Feature Importance Attribution",
        }

        if hasattr(model, "feature_importances_"):
            importances = model.feature_importances_
            top_indices = np.argsort(importances)[::-1][:top_n]

            top_feats = []
            for idx in top_indices:
                name = (
                    feature_names[idx]
                    if feature_names and idx < len(feature_names)
                    else f"feature_{idx}"
                )
                top_feats.append(
                    {
                        "feature": name,
                        "importance": round(float(importances[idx]), 4),
                        "value": round(float(feats[idx]), 4) if idx < len(feats) else 0.0,
                    }
                )
            explanation["top_features"] = top_feats

        return explanation

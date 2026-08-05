"""
Data preprocessing pipeline for ML model inference.

Handles feature vector normalization, scaling, and array reshaping
for ML model input compatibility.
"""

from typing import Any, Optional, cast

import numpy as np

from utils.logger import get_logger

logger = get_logger(__name__)


def preprocess_feature_vector(raw_features: np.ndarray, scaler: Optional[Any] = None) -> np.ndarray:
    """
    Preprocess raw feature vector for machine learning model inference.

    Args:
        raw_features: 1D or 2D NumPy array of raw features.
        scaler: Optional Scikit-learn Scaler (StandardScaler / MinMaxScaler) instance.

    Returns:
        2D NumPy array of shape (1, num_features) ready for model.predict().
    """
    features = np.asarray(raw_features, dtype=np.float64)
    if features.ndim == 1:
        features = features.reshape(1, -1)

    if scaler is not None:
        try:
            return cast(np.ndarray, scaler.transform(features))
        except Exception as e:
            logger.warning(f"Scaler transformation failed, using raw features: {e}")

    return cast(np.ndarray, features)

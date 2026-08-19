"""
Machine Learning Model Registry & Artifact Management Infrastructure.

Supports versioning, model metadata loading, fallback logic, ONNX runtime,
scikit-learn joblib artifacts, and confidence estimation.
"""

from __future__ import annotations

import json
import os
import threading
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import joblib  # type: ignore

from utils.logger import get_logger
from utils.profiler import profile_function

logger = get_logger(__name__)


@dataclass
class ModelMetadata:
    """Metadata schema for serialized machine learning models."""

    name: str
    version: str
    task_type: str  # "regression" | "classification"
    dataset: str
    algorithm: str
    feature_dim: int
    training_date: str
    metrics: Dict[str, float]
    prediction_source: str = "Machine Learning"
    data_origin: str = "unknown"
    validation_status: str = "not documented"


@dataclass
class InferenceResult:
    """Standard container for ML model inference outputs."""

    prediction: Any
    confidence: float
    model_version: str
    dataset: str
    training_date: str
    metrics: Dict[str, float]
    prediction_source: str
    feature_importance: Optional[Dict[str, float]] = None


class ModelRegistry:
    """
    Centralized, thread-safe Machine Learning Model Registry.

    Loads and caches model artifacts (.joblib, .onnx, .pkl) and metadata
    from the models/ directory.
    """

    def __init__(self, model_dir: Optional[Path] = None) -> None:
        self.model_dir = model_dir or Path("models")
        self._models: Dict[str, Any] = {}
        self._metadata: Dict[str, ModelMetadata] = {}
        self._lock = threading.Lock()

    @profile_function(operation="load_model")
    def get_model(self, name: str) -> Optional[Tuple[Any, Optional[ModelMetadata]]]:
        """
        Retrieve a loaded model and its metadata by name using thread-safe double-checked locking.
        """
        if name in self._models:
            return self._models[name], self._metadata.get(name)

        with self._lock:
            if name in self._models:
                return self._models[name], self._metadata.get(name)

            loaded = self._load_artifact(name)
            if loaded is not None:
                model_obj, meta = loaded
                self._models[name] = model_obj
                if meta:
                    self._metadata[name] = meta
                return model_obj, meta

            return None

    def _load_artifact(self, name: str) -> Optional[Tuple[Any, Optional[ModelMetadata]]]:
        """Attempt loading artifact from models/ directory."""
        meta_path = self.model_dir / f"{name}_metadata.json"
        metadata: Optional[ModelMetadata] = None

        if meta_path.exists():
            try:
                with open(meta_path, "r", encoding="utf-8") as f:
                    raw_meta = json.load(f)
                    metadata = ModelMetadata(**raw_meta)
            except Exception as e:
                logger.warning(f"Failed to load metadata for {name}: {e}")

        # 1. Try joblib format
        joblib_path = self.model_dir / f"{name}.joblib"
        if os.path.exists(str(joblib_path)):
            try:
                model_obj = joblib.load(joblib_path)
                logger.info(f"Loaded joblib model: {name}")
                return model_obj, metadata
            except Exception as e:
                logger.error(f"Error loading joblib model {name}: {e}")

        # 2. Try Pickle format (.pkl)
        pkl_path = self.model_dir / f"{name}.pkl"
        if os.path.exists(str(pkl_path)):
            try:
                import pickle

                with open(pkl_path, "rb") as f:
                    model_obj = pickle.load(f)
                logger.info(f"Loaded pickle model: {name}")
                return model_obj, metadata
            except Exception as e:
                logger.error(f"Error loading pickle model {name}: {e}")

        # 3. Try ONNX format
        onnx_path = self.model_dir / f"{name}.onnx"
        if os.path.exists(str(onnx_path)):
            try:
                import onnxruntime as ort  # type: ignore

                session = ort.InferenceSession(str(onnx_path))
                logger.info(f"Loaded ONNX model session: {name}")
                return session, metadata
            except Exception as e:
                logger.error(f"Error loading ONNX model {name}: {e}")

        return None

    @property
    def _loaded_models(self) -> Dict[str, Any]:
        """Backward compatibility alias for unit test inspection."""
        return self._models

    def clear(self) -> None:
        """Clear all loaded models and metadata from registry."""
        with self._lock:
            self._models.clear()
            self._metadata.clear()

    def unload(self, name: str) -> bool:
        """Unload a specific model by name."""
        with self._lock:
            existed = name in self._models
            self._models.pop(name, None)
            self._metadata.pop(name, None)
            return existed


# Global Model Registry Instance
global_model_registry = ModelRegistry()


def get_model(name: str) -> Optional[Any]:
    """Backward compatibility wrapper for global model registry."""
    res = global_model_registry.get_model(name)
    if res is not None:
        return res[0]
    return None


def get_model_metadata(name: str) -> Optional[ModelMetadata]:
    """Return metadata for an available artifact, loading it if necessary."""
    res = global_model_registry.get_model(name)
    return res[1] if res is not None else None


def load_model(name: str) -> Optional[Any]:
    """Alias for get_model."""
    return get_model(name)


def unload_model(name: str) -> bool:
    """Unload specific model from global registry."""
    if name in _loaded_models:
        del _loaded_models[name]
        return True
    return False


def clear_loaded_models() -> None:
    """Clear all models from global registry."""
    global_model_registry.clear()


# Module-level alias for legacy tests patching ai.model_loader._loaded_models
_loaded_models = global_model_registry._models

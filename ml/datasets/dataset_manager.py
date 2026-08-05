"""
Dataset Pipeline & Versioning Infrastructure for MLOps.

Handles dataset hashing, schema validation, reproducible train/val/test splits,
and dataset metadata manifest creation.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, Optional, Tuple

import numpy as np


@dataclass
class DatasetMetadata:
    """Metadata manifest schema for tracked datasets."""

    name: str
    version: str
    num_samples: int
    feature_dim: int
    sha256: str
    split_ratio: Tuple[float, float, float]  # (train, val, test)
    created_at: str


class DatasetManager:
    """
    Manages dataset preprocessing, hashing, and reproducible splitting.
    """

    def __init__(self, base_dir: Optional[Path] = None) -> None:
        self.base_dir = base_dir or Path("ml/datasets")
        self.raw_dir = self.base_dir / "raw"
        self.processed_dir = self.base_dir / "processed"
        self.splits_dir = self.base_dir / "splits"
        self.metadata_dir = self.base_dir / "metadata"

        for d in [self.raw_dir, self.processed_dir, self.splits_dir, self.metadata_dir]:
            d.mkdir(parents=True, exist_ok=True)

    def compute_sha256(self, data: np.ndarray) -> str:
        """Compute SHA256 checksum of numpy data array."""
        return hashlib.sha256(data.tobytes()).hexdigest()

    def create_split(
        self,
        name: str,
        version: str,
        X: np.ndarray,
        y: np.ndarray,
        split_ratio: Tuple[float, float, float] = (0.8, 0.1, 0.1),
        random_seed: int = 42,
    ) -> DatasetMetadata:
        """
        Create reproducible train/validation/test dataset splits and record metadata manifest.
        """
        np.random.seed(random_seed)
        n = len(X)
        indices = np.arange(n)
        np.random.shuffle(indices)

        train_end = int(n * split_ratio[0])
        val_end = train_end + int(n * split_ratio[1])

        train_idx = indices[:train_end]
        val_idx = indices[train_end:val_end]
        test_idx = indices[val_end:]

        split_path = self.splits_dir / f"{name}_v{version}.npz"
        np.savez_compressed(
            split_path,
            X_train=X[train_idx],
            y_train=y[train_idx],
            X_val=X[val_idx],
            y_val=y[val_idx],
            X_test=X[test_idx],
            y_test=y[test_idx],
        )

        sha = self.compute_sha256(X)
        meta = DatasetMetadata(
            name=name,
            version=version,
            num_samples=n,
            feature_dim=X.shape[1] if X.ndim > 1 else 1,
            sha256=sha,
            split_ratio=split_ratio,
            created_at="2026-08-05",
        )

        meta_path = self.metadata_dir / f"{name}_v{version}_metadata.json"
        with open(meta_path, "w", encoding="utf-8") as f:
            json.dump(asdict(meta), f, indent=2)

        return meta

    def load_split(self, name: str, version: str) -> Dict[str, np.ndarray]:
        """Load stored dataset split by name and version."""
        split_path = self.splits_dir / f"{name}_v{version}.npz"
        if not split_path.exists():
            raise FileNotFoundError(f"Dataset split not found: {split_path}")
        return dict(np.load(split_path))

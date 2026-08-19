"""Preflight checks for the one-time held-out evaluation of a real-data model."""

from __future__ import annotations

import csv
import json
from collections import Counter
from pathlib import Path
from typing import Any, Dict


class HeldoutEvaluationError(ValueError):
    """Raised when a dataset cannot support an honest held-out evaluation."""


def validate_heldout_dataset(dataset_csv: Path, manifest_path: Path) -> Dict[str, Any]:
    """Verify manifest status, split integrity and minimum test-set representation.

    This performs no fitting and no metric calculation. It is a guard that must pass
    before a model evaluation script reads the test labels.
    """
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("status") != "curated_real_data_pending_independent_review":
        raise HeldoutEvaluationError("dataset manifest is not approved for held-out preflight")
    with dataset_csv.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    required = {"smiles", "scaffold", "target_uniprot", "paffinity", "split"}
    if not rows or not required.issubset(rows[0]):
        raise HeldoutEvaluationError("dataset does not contain the required curated split columns")
    scaffold_splits: Dict[str, set[str]] = {"train": set(), "validation": set(), "test": set()}
    for row in rows:
        split = row["split"]
        if split not in scaffold_splits:
            raise HeldoutEvaluationError(f"unknown split: {split}")
        scaffold_splits[split].add(row["scaffold"])
    if any(scaffold_splits[left] & scaffold_splits[right] for left in scaffold_splits for right in scaffold_splits if left != right):
        raise HeldoutEvaluationError("scaffold leakage between train/validation/test splits")
    counts = Counter(row["split"] for row in rows)
    if not counts["train"] or not counts["validation"] or not counts["test"]:
        raise HeldoutEvaluationError("all three splits must contain records before model evaluation")
    return {"status": "preflight_passed", "record_counts": dict(counts), "scaffold_counts": {key: len(value) for key, value in scaffold_splits.items()}, "test_labels_may_be_read": True}

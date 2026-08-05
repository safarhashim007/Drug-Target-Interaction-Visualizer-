"""
Experiment Tracker & Metadata Manager for MLOps.

Logs parameters, dataset versions, random seeds, evaluation metrics, and artifacts
to ml/experiments/<experiment_id>.json.
"""

from __future__ import annotations

import json
import uuid
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Dict, Optional


@dataclass
class ExperimentConfig:
    """Configuration parameter schema for an ML experiment run."""

    experiment_name: str
    dataset_name: str
    dataset_version: str
    algorithm: str
    hyperparameters: Dict[str, Any]
    random_seed: int = 42


@dataclass
class ExperimentResult:
    """Logged outputs and performance metrics for an ML experiment run."""

    experiment_id: str
    config: ExperimentConfig
    metrics: Dict[str, float]
    execution_time_seconds: float
    status: str = "COMPLETED"


class ExperimentTracker:
    """
    Manages experiment runs, metrics logging, and artifact tracking.
    """

    def __init__(self, experiment_dir: Optional[Path] = None) -> None:
        self.exp_dir = experiment_dir or Path("ml/experiments")
        self.exp_dir.mkdir(parents=True, exist_ok=True)

    def log_experiment(
        self,
        config: ExperimentConfig,
        metrics: Dict[str, float],
        execution_time: float,
    ) -> ExperimentResult:
        """Record and serialize an experiment run to JSON."""
        exp_id = f"exp_{uuid.uuid4().hex[:8]}"
        res = ExperimentResult(
            experiment_id=exp_id,
            config=config,
            metrics=metrics,
            execution_time_seconds=round(execution_time, 4),
        )

        out_path = self.exp_dir / f"{exp_id}.json"
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump(asdict(res), f, indent=2)

        return res

    def list_experiments(self) -> Dict[str, Dict[str, Any]]:
        """List all tracked experiment manifests."""
        experiments = {}
        for p in self.exp_dir.glob("exp_*.json"):
            try:
                with open(p, "r", encoding="utf-8") as f:
                    data = json.load(f)
                    experiments[data["experiment_id"]] = data
            except Exception:
                continue
        return experiments

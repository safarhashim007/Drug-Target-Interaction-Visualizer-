"""
Workflow State and Execution Tracker for Copilot.
"""

from __future__ import annotations

import time
from enum import Enum
from typing import Any, Dict, List, Optional


class WorkflowState(str, Enum):
    QUEUED = "Queued"
    RUNNING = "Running"
    COMPLETED = "Completed"
    FAILED = "Failed"
    CANCELLED = "Cancelled"


class WorkflowTracker:
    """Tracks state and progress percentage (0-100%) for a Copilot execution."""

    def __init__(self, workflow_id: str, input_query: str) -> None:
        self.workflow_id = workflow_id
        self.input_query = input_query
        self.state = WorkflowState.QUEUED
        self.progress_percent = 0
        self.current_step = "Queued"
        self.completed_steps: List[str] = []
        self.start_time = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        self.end_time: Optional[str] = None
        self.error: Optional[str] = None

    def update_step(self, step_name: str, percent: int) -> None:
        self.state = WorkflowState.RUNNING
        self.current_step = step_name
        self.progress_percent = min(100, max(0, percent))
        if step_name not in self.completed_steps:
            self.completed_steps.append(step_name)

    def mark_completed(self) -> None:
        self.state = WorkflowState.COMPLETED
        self.progress_percent = 100
        self.current_step = "Completed"
        self.end_time = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())

    def mark_failed(self, error_message: str) -> None:
        self.state = WorkflowState.FAILED
        self.error = error_message
        self.current_step = "Failed"
        self.end_time = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())

    def to_dict(self) -> Dict[str, Any]:
        return {
            "workflow_id": self.workflow_id,
            "input_query": self.input_query,
            "status": self.state.value,
            "progress_percent": self.progress_percent,
            "current_step": self.current_step,
            "completed_steps": self.completed_steps,
            "start_time": self.start_time,
            "end_time": self.end_time,
            "error": self.error,
        }

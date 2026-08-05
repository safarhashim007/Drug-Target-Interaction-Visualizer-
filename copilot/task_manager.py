"""
Thread-Safe Task Manager for Copilot Execution History & Background Jobs.
"""

from __future__ import annotations

import threading
from typing import Any, Dict, List, Optional

from copilot.workflow_engine import WorkflowTracker


class TaskManager:
    """Manages workflow task tracking, status lookup, and execution history."""

    def __init__(self) -> None:
        self._trackers: Dict[str, WorkflowTracker] = {}
        self._results: Dict[str, Dict[str, Any]] = {}
        self._lock = threading.Lock()

    def register_task(self, tracker: WorkflowTracker) -> None:
        with self._lock:
            self._trackers[tracker.workflow_id] = tracker

    def store_result(self, workflow_id: str, result: Dict[str, Any]) -> None:
        with self._lock:
            self._results[workflow_id] = result
            if workflow_id in self._trackers:
                self._trackers[workflow_id].mark_completed()

    def get_status(self, workflow_id: str) -> Optional[Dict[str, Any]]:
        with self._lock:
            tracker = self._trackers.get(workflow_id)
            if not tracker:
                return None
            return tracker.to_dict()

    def get_result(self, workflow_id: str) -> Optional[Dict[str, Any]]:
        with self._lock:
            return self._results.get(workflow_id)

    def list_history(self) -> List[Dict[str, Any]]:
        with self._lock:
            history = []
            for wid, tracker in self._trackers.items():
                item = tracker.to_dict()
                item["has_result"] = wid in self._results
                history.append(item)
            return sorted(history, key=lambda x: x.get("start_time", ""), reverse=True)


# Global TaskManager singleton instance
global_task_manager = TaskManager()

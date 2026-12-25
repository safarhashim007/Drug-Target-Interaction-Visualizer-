"""
Project & Research Workspace Manager.

Provides thread-safe in-memory/cache project management, compound libraries,
experiment history, and tagging.
"""

from __future__ import annotations

import threading
import uuid
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional


@dataclass
class Project:
    """Project entity data class."""

    id: str
    name: str
    description: str
    created_at: str
    tags: List[str] = field(default_factory=list)
    compounds: List[str] = field(default_factory=list)
    experiment_ids: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


class ProjectManager:
    """Thread-safe Project Manager repository."""

    def __init__(self) -> None:
        self._projects: Dict[str, Project] = {}
        self._lock = threading.Lock()

        # Seed initial default project
        self.create_project(
            "Default Project", "Default research project workspace", tags=["default"]
        )

    def create_project(
        self, name: str, description: str = "", tags: Optional[List[str]] = None
    ) -> Project:
        """Create a new research project."""
        with self._lock:
            pid = f"proj_{uuid.uuid4().hex[:8]}"
            proj = Project(
                id=pid,
                name=name,
                description=description,
                created_at=datetime.now(timezone.utc).isoformat(),
                tags=tags or [],
            )
            self._projects[pid] = proj
            return proj

    def get_project(self, project_id: str) -> Optional[Project]:
        """Retrieve project by ID."""
        with self._lock:
            return self._projects.get(project_id)

    def list_projects(self) -> List[Project]:
        """List all research projects."""
        with self._lock:
            return list(self._projects.values())


# Global ProjectManager instance
global_project_manager = ProjectManager()

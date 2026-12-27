"""
Project & Research Workspace Manager.

Provides thread-safe in-memory/cache project management, compound libraries,
experiment history, and tagging.
"""

from __future__ import annotations

import json
import sqlite3
import threading
import uuid
from contextlib import closing
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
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


class SQLiteProjectManager:
    """Single-account project store shared across app processes on one filesystem.

    Persistence depends on the host volume; Render Free remains disposable.
    """

    def __init__(self, database_path: str) -> None:
        self.database_path = database_path
        Path(database_path).parent.mkdir(parents=True, exist_ok=True)
        with closing(sqlite3.connect(database_path, timeout=10)) as connection:
            with connection:
                connection.execute(
                    "CREATE TABLE IF NOT EXISTS projects (id TEXT PRIMARY KEY, payload TEXT NOT NULL)"
                )

    def create_project(
        self, name: str, description: str = "", tags: Optional[List[str]] = None
    ) -> Project:
        project = Project(
            id="proj_" + uuid.uuid4().hex,
            name=name,
            description=description,
            created_at=datetime.now(timezone.utc).isoformat(),
            tags=tags or [],
        )
        with closing(sqlite3.connect(self.database_path, timeout=10)) as connection:
            with connection:
                connection.execute(
                    "INSERT INTO projects (id, payload) VALUES (?, ?)",
                    (project.id, json.dumps(project.to_dict())),
                )
        return project

    def get_project(self, project_id: str) -> Optional[Project]:
        with closing(sqlite3.connect(self.database_path, timeout=10)) as connection:
            row = connection.execute(
                "SELECT payload FROM projects WHERE id = ?", (project_id,)
            ).fetchone()
        return Project(**json.loads(row[0])) if row else None

    def list_projects(self) -> List[Project]:
        with closing(sqlite3.connect(self.database_path, timeout=10)) as connection:
            rows = connection.execute("SELECT payload FROM projects ORDER BY rowid").fetchall()
        return [Project(**json.loads(row[0])) for row in rows]


# Legacy in-memory helper retained for library callers. API uses its app-owned store.
global_project_manager = ProjectManager()

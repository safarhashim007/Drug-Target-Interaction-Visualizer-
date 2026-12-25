"""
Unit tests for Version 4.4 Research Workspace features and API endpoints.
"""

from datetime import datetime, timedelta
from typing import Any

from workspace.comparison_engine import MoleculeComparisonEngine
from workspace.project_manager import ProjectManager
from workspace.report_builder import ReportBuilder


def test_project_manager() -> None:
    pm = ProjectManager()
    proj = pm.create_project(
        "Oncology Target Lead", "EGFR inhibitor optimization", tags=["oncology"]
    )
    assert proj.id.startswith("proj_")
    assert proj.name == "Oncology Target Lead"
    assert datetime.fromisoformat(proj.created_at).utcoffset() == timedelta(0)

    retrieved = pm.get_project(proj.id)
    assert retrieved is not None
    assert retrieved.name == "Oncology Target Lead"


def test_comparison_engine() -> None:
    smiles_list = ["CC(=O)OC1=CC=CC=C1C(=O)O", "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O"]
    res = MoleculeComparisonEngine.compare_molecules(smiles_list)
    assert res["total_compared"] == 2
    assert len(res["compounds"]) == 2
    assert res["compounds"][0]["mw"] > 0


def test_report_builder() -> None:
    res = ReportBuilder.build_report("CC(=O)OC1=CC=CC=C1C(=O)O", "Aspirin Lead Report")
    assert res["title"] == "Aspirin Lead Report"
    assert "Aqueous Solubility" in res["markdown"]


def test_workspace_api_endpoints(client: Any) -> None:
    # 1. Create Project
    res1 = client.post("/api/v1/projects", json={"name": "Test Project", "description": "Desc"})
    assert res1.status_code == 201
    pid = res1.get_json()["id"]

    # 2. Get Project
    res2 = client.get(f"/api/v1/projects/{pid}")
    assert res2.status_code == 200

    # 3. Compare Endpoint
    res3 = client.post("/api/v1/compare", json={"smiles_list": ["CC(=O)O", "CCO"]})
    assert res3.status_code == 200
    assert res3.get_json()["total_compared"] == 2

    # 4. Report Endpoint
    res4 = client.post("/api/v1/report", json={"smiles": "CC(=O)O"})
    assert res4.status_code == 200
    assert "markdown" in res4.get_json()

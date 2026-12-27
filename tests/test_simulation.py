from tests.helpers import authenticated_test_client
"""
Unit tests for Molecular Dynamics Simulation framework, Trajectory Analyzer,
Energy Profiler, Stability Scorer, Exports, and API Endpoints.
"""

from typing import Any, Generator

import pytest

from ai.energy_analysis import EnergyAnalyzer, EnergyFrame
from ai.forcefield import ForceFieldManager
from ai.molecular_dynamics import simulate_complex
from ai.simulation import (
    DeterministicSimulationEngine,
    OpenMMSimulationEngine,
    SimulationJob,
    SimulationState,
)
from ai.stability import StabilityScorer, calculate_stability_score
from ai.trajectory import Trajectory, TrajectoryAnalyzer, TrajectoryFrame
from app import create_app
from utils.export import export_simulation_csv, export_simulation_report


class TestSimulationCore:
    """Tests for SimulationEngine, Job states, ForceFieldManager."""

    def test_simulation_job_lifecycle(self) -> None:
        job = SimulationJob(
            job_id="job-123",
            smiles="CC(=O)OC1=CC=CC=C1C(=O)O",
            target_symbol="EGFR",
            simulation_time_ns=10.0,
        )
        assert job.state == SimulationState.QUEUED
        job.state = SimulationState.PREPARING_SYSTEM
        assert job.state == SimulationState.PREPARING_SYSTEM
        job.state = SimulationState.COMPLETED
        assert job.state == SimulationState.COMPLETED

    def test_forcefield_manager(self) -> None:
        ff = ForceFieldManager()
        topo = ff.prepare_topology("CC(=O)OC1=CC=CC=C1C(=O)O", "EGFR")
        assert topo.protein_symbol == "EGFR"
        assert topo.total_atoms > 1000
        assert "AMBER" in topo.forcefield

    def test_deterministic_simulation_engine(self) -> None:
        engine = DeterministicSimulationEngine()
        assert engine.name == "DeterministicSimulationEngine"
        assert engine.is_placeholder is True

        topo, traj, energies, meta = engine.run_simulation(
            "CC(=O)OC1=CC=CC=C1C(=O)O", "EGFR", simulation_time_ns=5.0
        )
        assert len(traj.frames) > 0
        assert len(energies) > 0
        assert meta["placeholder"] is True

    def test_openmm_simulation_engine_fallback(self) -> None:
        engine = OpenMMSimulationEngine()
        assert engine.name == "OpenMMSimulationEngine"
        topo, traj, energies, meta = engine.run_simulation(
            "CC(=O)OC1=CC=CC=C1C(=O)O", "EGFR", simulation_time_ns=5.0
        )
        assert len(traj.frames) > 0
        assert "engine" in meta


class TestTrajectoryAndEnergyAnalyzers:
    """Tests for TrajectoryAnalyzer, EnergyAnalyzer, and MM/GBSA calculation."""

    def test_trajectory_analyzer(self) -> None:
        frames = [
            TrajectoryFrame(
                time_ps=10.0,
                rmsd=1.2,
                rmsf=[0.5, 0.6],
                radius_of_gyration=14.5,
                hbond_count=3,
                com_distance=3.5,
                ligand_mobility=0.8,
            ),
            TrajectoryFrame(
                time_ps=20.0,
                rmsd=1.4,
                rmsf=[0.6, 0.7],
                radius_of_gyration=14.6,
                hbond_count=4,
                com_distance=3.6,
                ligand_mobility=0.9,
            ),
        ]
        traj = Trajectory(frames=frames)
        analyzer = TrajectoryAnalyzer()
        summary = analyzer.analyze(traj)

        assert summary["mean_rmsd"] == 1.3
        assert summary["max_rmsd"] == 1.4
        assert summary["hbond_persistence"] == 1.0
        assert summary["secondary_structure_stability"] > 0.0

    def test_trajectory_analyzer_empty_fallback(self) -> None:
        traj = Trajectory(frames=[])
        analyzer = TrajectoryAnalyzer()
        summary = analyzer.analyze(traj)
        assert summary["mean_rmsd"] == 0.0

    def test_energy_analyzer(self) -> None:
        eframes = [
            EnergyFrame(
                time_ps=10.0,
                potential_energy_kj=-450000.0,
                kinetic_energy_kj=85000.0,
                total_energy_kj=-365000.0,
            )
        ]
        analyzer = EnergyAnalyzer()
        summary = analyzer.analyze(eframes)
        assert summary["mean_potential_energy_kj"] == -450000.0

        mmgbsa = analyzer.estimate_mmgbsa(mean_rmsd=1.2, hbond_persistence=0.8, affinity_pkd=8.5)
        assert mmgbsa["delta_g_bind_kcal"] < 0.0

    def test_energy_analyzer_empty_fallback(self) -> None:
        analyzer = EnergyAnalyzer()
        summary = analyzer.analyze([])
        assert summary["mean_potential_energy_kj"] == 0.0


class TestStabilityScorer:
    """Tests for StabilityScorer and classifications."""

    def test_calculate_stability_score_classification(self) -> None:
        scorer = StabilityScorer()
        traj_sum = {
            "mean_rmsd": 1.1,
            "max_rmsd": 1.5,
            "hbond_persistence": 0.9,
            "ligand_mobility_index": 0.8,
            "total_frames": 100,
        }
        mmgbsa = {"delta_g_bind_kcal": -10.5}

        score_res = scorer.calculate_stability_score(traj_sum, mmgbsa)
        assert score_res.overall_score >= 0.70
        assert score_res.classification in ["Highly Stable", "Stable"]

    def test_unstable_classification(self) -> None:
        traj_sum = {
            "mean_rmsd": 5.0,
            "max_rmsd": 6.5,
            "hbond_persistence": 0.0,
            "ligand_mobility_index": 4.5,
            "total_frames": 50,
        }
        mmgbsa = {"delta_g_bind_kcal": 2.0}

        score_res = calculate_stability_score(traj_sum, mmgbsa)
        assert score_res.overall_score < 0.50
        assert score_res.classification == "Unstable"


class TestSimulationOrchestrationAndExport:
    """Tests for simulate_complex(), simulation_service, and export functions."""

    def test_simulate_complex_orchestration(self) -> None:
        res = simulate_complex("CC(=O)OC1=CC=CC=C1C(=O)O", "EGFR", simulation_time_ns=5.0)
        assert "job_id" in res
        assert res["simulation"]["engine"] in [
            "DeterministicSimulationEngine",
            "OpenMMSimulationEngine",
        ]
        assert "stability" in res
        assert "summary" in res

    def test_export_simulation_csv_and_report(self) -> None:
        res = simulate_complex("CC(=O)OC1=CC=CC=C1C(=O)O", "EGFR", simulation_time_ns=5.0)
        csv_data = export_simulation_csv(res)
        assert "Time (ps)" in csv_data
        assert "RMSD (Å)" in csv_data

        report = export_simulation_report(res)
        assert "Molecular Dynamics" in report
        assert "Overall Stability Score" in report


class TestSimulateComplexAPIEndpoint:
    """Tests for Flask API endpoints."""

    @pytest.fixture
    def client(self) -> Generator[Any, None, None]:
        app = create_app()
        app.config["TESTING"] = True
        with authenticated_test_client(app) as client:
            yield client

    def test_simulate_complex_endpoint_json(self, client: Any) -> None:
        response = client.post(
            "/api/v1/simulate-complex",
            json={
                "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
                "target_symbol": "EGFR",
                "simulation_time_ns": 5,
            },
        )
        assert response.status_code == 200
        data = response.get_json()
        assert "job_id" in data
        assert "simulation" in data
        assert "stability" in data

    def test_simulate_complex_endpoint_csv_export(self, client: Any) -> None:
        response = client.post(
            "/api/v1/simulate-complex",
            json={"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O", "format": "csv"},
        )
        assert response.status_code == 200
        assert "text/csv" in response.headers["Content-Type"]
        assert "Time (ps)" in response.get_data(as_text=True)

    def test_simulate_complex_endpoint_report_export(self, client: Any) -> None:
        response = client.post(
            "/api/v1/simulate-complex",
            json={"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O", "format": "report"},
        )
        assert response.status_code == 200
        assert "text/plain" in response.headers["Content-Type"]
        assert "Simulation Report" in response.get_data(as_text=True)

    def test_simulate_complex_invalid_smiles(self, client: Any) -> None:
        response = client.post("/api/v1/simulate-complex", json={"smiles": ""})
        assert response.status_code == 400
        data = response.get_json()
        assert "error" in data

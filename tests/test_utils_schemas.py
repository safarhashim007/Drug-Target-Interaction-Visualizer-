"""
Tests for utility helpers, TTLCache, custom exceptions, dataclass schemas, and AI stubs.
"""

import time

import pytest

from ai.inference import predict_binding_affinity
from schemas.compound import AnalysisResponse, CompoundResponse, TargetInteraction
from schemas.errors import ErrorResponse
from schemas.knowledge_graph import CytoscapeGraphSchema, GraphStatisticsSchema
from schemas.repurposing import (
    CandidateDiseaseSchema,
    RepurposeRequestSchema,
    RepurposeResponseSchema,
)
from schemas.simulation import (
    EnergySummarySchema,
    SimulateComplexRequestSchema,
    SimulateComplexResponseSchema,
    StabilityResponseSchema,
    TrajectorySummarySchema,
)
from utils.exceptions import (
    AppBaseError,
    InvalidCompoundError,
    InvalidSmilesError,
    PubChemUnavailableError,
    RDKitCalculationError,
    ValidationError,
    VisualizationError,
)
from utils.helpers import TTLCache


class TestTTLCache:
    """Tests for the thread-safe TTLCache utility."""

    def test_cache_set_and_get(self) -> None:
        """Cache should store and retrieve values within TTL."""
        cache: TTLCache[str, str] = TTLCache(default_ttl=10)
        cache.set("key1", "val1")
        assert cache.get("key1") == "val1"
        assert len(cache) == 1

    def test_cache_expiration(self) -> None:
        """Expired keys should return None and be removed."""
        cache: TTLCache[str, str] = TTLCache(default_ttl=1)
        cache.set("key1", "val1", ttl=0)  # Expires immediately
        time.sleep(0.01)
        assert cache.get("key1") is None
        assert len(cache) == 0

    def test_cache_missing_key(self) -> None:
        """Missing key should return None."""
        cache: TTLCache[str, str] = TTLCache()
        assert cache.get("nonexistent") is None

    def test_cache_eviction_on_max_size(self) -> None:
        """Cache should evict oldest entry when max_size is reached."""
        cache: TTLCache[str, int] = TTLCache(default_ttl=60, max_size=2)
        cache.set("a", 1)
        time.sleep(0.01)
        cache.set("b", 2)
        time.sleep(0.01)
        cache.set("c", 3)  # Should evict 'a'

        assert cache.get("a") is None
        assert cache.get("b") == 2
        assert cache.get("c") == 3

    def test_cache_clear(self) -> None:
        """Clear should remove all entries."""
        cache: TTLCache[str, int] = TTLCache()
        cache.set("a", 1)
        cache.set("b", 2)
        cache.clear()
        assert len(cache) == 0
        assert cache.get("a") is None


class TestExceptions:
    """Tests for custom exception classes."""

    def test_app_base_error(self) -> None:
        """Base error should store message and status code."""
        err = AppBaseError("custom message", status_code=418)
        assert err.message == "custom message"
        assert err.status_code == 418
        assert str(err) == "custom message"

    def test_validation_error(self) -> None:
        """ValidationError default status should be 400."""
        err = ValidationError("invalid field")
        assert err.status_code == 400
        assert "invalid field" in err.message

    def test_invalid_smiles_error(self) -> None:
        """InvalidSmilesError should include SMILES detail."""
        err = InvalidSmilesError("CCCC")
        assert err.status_code == 400
        assert "CCCC" in err.message

    def test_invalid_compound_error(self) -> None:
        """InvalidCompoundError should include query detail and status 404."""
        err = InvalidCompoundError("UnknownDrug")
        assert err.status_code == 404
        assert "UnknownDrug" in err.message

    def test_pubchem_unavailable_error(self) -> None:
        """PubChemUnavailableError status code should be 502."""
        err = PubChemUnavailableError("Connection reset")
        assert err.status_code == 502

    def test_rdkit_calculation_error(self) -> None:
        """RDKitCalculationError status code should be 500."""
        err = RDKitCalculationError("MolWt failed")
        assert err.status_code == 500

    def test_visualization_error(self) -> None:
        """VisualizationError status code should be 500."""
        err = VisualizationError("SVG failed")
        assert err.status_code == 500


class TestSchemas:
    """Tests for dataclass schemas."""

    def test_compound_response_schema(self) -> None:
        """CompoundResponse schema should convert to dictionary."""
        resp = CompoundResponse(name="Aspirin", smiles="CC(=O)...", mw=180.16)
        data = resp.to_dict()
        assert data["name"] == "Aspirin"
        assert data["mw"] == 180.16

    def test_target_interaction_schema(self) -> None:
        """TargetInteraction schema should convert to dictionary."""
        target = TargetInteraction(
            name="GPCR", cls="Receptor", aff=0.75, conf="high", col="#123456"
        )
        data = target.to_dict()
        assert data["name"] == "GPCR"
        assert data["conf"] == "high"

    def test_analysis_response_schema(self) -> None:
        """AnalysisResponse schema should convert to dictionary with targets."""
        target = TargetInteraction(
            name="GPCR", cls="Receptor", aff=0.75, conf="high", col="#123456"
        )
        analysis = AnalysisResponse(
            name="Aspirin",
            smiles="CC(=O)OC1=CC=CC=C1C(=O)O",
            mw=180.16,
            logp=1.31,
            hbd=1,
            hba=3,
            tpsa=63.6,
            rot_bonds=3,
            qed=0.55,
            rings=1,
            aromatic_rings=1,
            fsp3=0.11,
            complexity=212.0,
            targets=[target],
            svg2d="<svg></svg>",
        )
        data = analysis.to_dict()
        assert data["name"] == "Aspirin"
        assert isinstance(data["targets"], list)
        assert data["targets"][0]["name"] == "GPCR"

    def test_error_response_schema(self) -> None:
        """ErrorResponse schema should omit status code in to_dict()."""
        err = ErrorResponse(error="Bad Request", status_code=400)
        data = err.to_dict()
        assert data == {"error": "Bad Request"}

    def test_repurposing_and_graph_schemas(self) -> None:
        """Test instantiation of v3.5 repurposing and knowledge graph schemas."""
        req = RepurposeRequestSchema(drug="Aspirin", top_n=5)
        assert req.drug == "Aspirin"

        dis = CandidateDiseaseSchema(name="Colorectal Cancer", confidence=0.89, evidence_score=0.91)
        assert dis.name == "Colorectal Cancer"

        resp = RepurposeResponseSchema(
            drug={"name": "Aspirin"}, candidate_diseases=[dis], summary="Text"
        )
        assert resp.drug["name"] == "Aspirin"

        stats = GraphStatisticsSchema(
            nodes=100, edges=200, connected_components=1, average_degree=4.0, density=0.04
        )
        assert stats.nodes == 100

        cy = CytoscapeGraphSchema(elements={}, groups={}, metadata={}, layout={})
        assert "elements" in cy.__dict__

    def test_simulation_schemas(self) -> None:
        """Test instantiation of v3.6 molecular dynamics schemas."""
        req = SimulateComplexRequestSchema(smiles="CC(=O)O", target_symbol="EGFR")
        assert req.target_symbol == "EGFR"

        traj = TrajectorySummarySchema(
            mean_rmsd=1.2,
            max_rmsd=1.5,
            mean_rg=14.5,
            hbond_persistence=0.9,
            mean_com_dist=3.5,
            ligand_mobility_index=0.8,
            secondary_structure_stability=0.85,
            total_frames=100,
        )
        assert traj.mean_rmsd == 1.2

        energies = EnergySummarySchema(
            mean_potential_energy_kj=-450000.0,
            mean_kinetic_energy_kj=85000.0,
            mean_total_energy_kj=-365000.0,
            mean_temperature_k=300.0,
            mean_pressure_bar=1.0,
        )
        assert energies.mean_potential_energy_kj == -450000.0

        stab = StabilityResponseSchema(score=0.91, confidence=0.95, classification="Highly Stable")
        assert stab.classification == "Highly Stable"

        sim_resp = SimulateComplexResponseSchema(
            job_id="job-1",
            simulation={"engine": "OpenMMSimulationEngine"},
            trajectory=traj,
            energies=energies,
            stability=stab,
            summary="Summary text",
        )
        assert sim_resp.job_id == "job-1"


class TestAiStubs:
    """Tests for AI pipeline stubs."""

    def test_predict_binding_affinity_stub(self) -> None:
        """Stub function should raise NotImplementedError."""
        with pytest.raises(NotImplementedError):
            predict_binding_affinity("CCO", "MKVL")

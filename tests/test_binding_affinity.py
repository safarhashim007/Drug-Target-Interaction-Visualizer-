"""
Tests for Version 3.2 — Drug-Target Binding Affinity Prediction.

Covers:
- Protein FASTA parsing & validation
- Protein physicochemical property calculation (MW, pI, GRAVY, charge, aromaticity)
- Dense protein sequence embeddings (pluggable abstraction)
- Target protein database registry (EGFR, COX2, ACE2, DRD2)
- Interaction feature engineering (drug descriptors + protein descriptors + embeddings + compatibility)
- Binding affinity predictor (pKd score, probability, classification, confidence)
- ML model inference & fallback heuristics
- Deterministic biological explanation engine
- API endpoint POST /api/v1/predict-affinity & /api/predict-affinity
- Caching behavior and input validation error handling
"""

from typing import Any
from unittest.mock import MagicMock, patch

import numpy as np
import pytest
from rdkit import Chem  # type: ignore

from ai.binding_affinity import (
    classify_affinity,
    generate_affinity_summary,
    predict_binding_affinity,
)
from ai.interaction_features import extract_interaction_features
from ai.protein import (
    analyze_protein,
    parse_fasta,
    validate_protein_sequence,
)
from ai.protein_embeddings import generate_protein_embedding
from ai.target_database import get_target_fasta, list_known_targets
from schemas.binding_affinity import BindingAffinityResponse

VALID_FASTA = (
    ">sp|P00533|EGFR_HUMAN Epidermal growth factor receptor\n"
    "MRPSGTAGAALLALLAALCPASRALEEKKVCQGTSNKLTQLGTFEDHFLSLQRMFNNCEV"
    "VLGNLEITYVQRNYDLSFLKTIQEVAGYVLIALNTVERIPLENLQIIRGNMYYENSYALA"
)


class TestProteinProcessing:
    """Tests for protein parsing, validation, and physicochemical analysis."""

    def test_parse_fasta(self) -> None:
        """parse_fasta should extract header and sequence."""
        header, seq = parse_fasta(VALID_FASTA)
        assert header.startswith("sp|P00533|EGFR_HUMAN")
        assert seq.startswith("MRPSGTAGAALL")

    def test_validate_protein_sequence_valid(self) -> None:
        """Valid standard amino acids sequence returns True."""
        assert validate_protein_sequence("MRPSGTAGAALLALLAALCPAS") is True

    def test_validate_protein_sequence_invalid(self) -> None:
        """Sequence with non-standard characters or short length returns False."""
        assert validate_protein_sequence("MRPSGTAGAAXLL") is False  # X invalid
        assert validate_protein_sequence("MRPS") is False  # Too short

    def test_analyze_protein(self) -> None:
        """analyze_protein calculates valid physicochemical descriptors."""
        res = analyze_protein(VALID_FASTA)
        assert res["length"] > 50
        assert res["mw"] > 5000.0
        assert 3.0 <= res["isoelectric_point"] <= 12.0
        assert isinstance(res["hydrophobicity"], float)
        assert "aa_composition" in res

    def test_analyze_protein_invalid_raises(self) -> None:
        """Invalid protein sequence in analyze_protein raises ValueError."""
        with pytest.raises(ValueError):
            analyze_protein("INVALID_SEQ_WITH_123_NUMBERS")


class TestProteinEmbeddings:
    """Tests for protein sequence embedding generation."""

    def test_generate_protein_embedding_dimensions(self) -> None:
        """generate_protein_embedding should return L2-normalized 1D vector of length 128."""
        header, seq = parse_fasta(VALID_FASTA)
        emb = generate_protein_embedding(seq, embedding_dim=128)
        assert isinstance(emb, np.ndarray)
        assert emb.shape == (128,)
        assert np.isclose(np.linalg.norm(emb), 1.0, atol=1e-3)

    def test_empty_sequence_embedding(self) -> None:
        """Empty sequence should return zero vector."""
        emb = generate_protein_embedding("", embedding_dim=128)
        assert np.all(emb == 0.0)


class TestTargetDatabase:
    """Tests for built-in target protein sequence database."""

    def test_get_target_fasta_symbol(self) -> None:
        """get_target_fasta should retrieve FASTA for target symbol."""
        fasta = get_target_fasta("EGFR")
        assert fasta is not None
        assert "P00533" in fasta

    def test_get_target_fasta_uniprot_id(self) -> None:
        """get_target_fasta should retrieve FASTA for UniProt ID."""
        fasta = get_target_fasta("P35354")
        assert fasta is not None
        assert "COX2" in fasta

    def test_get_target_fasta_unknown_returns_none(self) -> None:
        """Unknown target should return None."""
        assert get_target_fasta("NON_EXISTENT_TARGET") is None

    def test_list_known_targets(self) -> None:
        """list_known_targets should return list of metadata dicts."""
        targets = list_known_targets()
        assert len(targets) >= 4
        symbols = [t["symbol"] for t in targets]
        assert "EGFR" in symbols
        assert "COX2" in symbols


class TestInteractionFeatures:
    """Tests for unified drug-target interaction feature extraction."""

    def test_extract_interaction_features(self) -> None:
        """extract_interaction_features returns 1D array of 1172 features."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        _, seq = parse_fasta(VALID_FASTA)
        feats = extract_interaction_features(mol, seq)
        assert isinstance(feats, np.ndarray)
        assert feats.shape == (1172,)


class TestBindingAffinityPredictor:
    """Tests for binding affinity prediction engine."""

    def test_classify_affinity_thresholds(self) -> None:
        """classify_affinity correctly assigns affinity classes."""
        assert classify_affinity(8.5) == "Strong Binder"
        assert classify_affinity(7.2) == "Moderate Binder"
        assert classify_affinity(5.8) == "Weak Binder"
        assert classify_affinity(4.2) == "Non Binder"

    def test_predict_binding_affinity_aspirin_egfr(self) -> None:
        """predict_binding_affinity returns complete response dictionary."""
        res = predict_binding_affinity("CC(=O)OC1=CC=CC=C1C(=O)O", VALID_FASTA)
        assert "protein" in res
        assert "molecule" in res
        assert "interaction" in res
        assert "prediction" in res
        assert "summary" in res

        pred = res["prediction"]
        assert 0.0 <= pred["binding_probability"] <= 1.0
        assert 0.0 <= pred["affinity_score"] <= 14.0
        assert pred["classification"] in (
            "Strong Binder",
            "Moderate Binder",
            "Weak Binder",
            "Non Binder",
        )
        assert pred["is_fallback"] is True
        assert "Exploratory screening signal" in pred["limitations"]

    def test_predict_binding_affinity_with_mock_model(self) -> None:
        """Mock trained ML model invocation."""
        mock_model = MagicMock()
        mock_model.predict.return_value = np.array([8.7])
        mock_model.predict_proba.return_value = np.array([[0.05, 0.95]])

        with patch("ai.binding_affinity.get_model", return_value=mock_model):
            res = predict_binding_affinity("CC(=O)O", VALID_FASTA)
            assert res["prediction"]["affinity_score"] == 8.7
            assert res["prediction"]["classification"] == "Strong Binder"
            assert res["prediction"]["binding_probability"] == 0.95


class TestBiologicalSummaryGenerator:
    """Tests for biological explanation engine."""

    def test_generate_affinity_summary(self) -> None:
        """generate_affinity_summary builds factual sentences."""
        protein = {"header": "EGFR Receptor"}
        molecule = {"smiles": "CC(=O)O"}
        prediction = {
            "binding_probability": 0.92,
            "affinity_score": 8.5,
            "classification": "Strong Binder",
            "confidence": 0.90,
        }
        interaction = {"pocket_hydrophobicity_match": True}

        summary = generate_affinity_summary(protein, molecule, prediction, interaction)
        assert "EGFR Receptor" in summary
        assert "strong binder" in summary
        assert "score: 8.5" in summary
        assert "hydrophobic alignment" in summary
        assert "not a validated affinity measurement" in summary


class TestBindingAffinityAPIEndpoint:
    """Tests for POST /api/v1/predict-affinity API endpoint."""

    def test_valid_affinity_prediction_request(self, client: Any) -> None:
        """POST /api/v1/predict-affinity should return HTTP 200."""
        payload = {
            "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
            "target_fasta": VALID_FASTA,
        }
        response = client.post("/api/v1/predict-affinity", json=payload)
        assert response.status_code == 200

        data = response.get_json()
        assert "protein" in data
        assert "molecule" in data
        assert "prediction" in data
        assert "summary" in data

    def test_target_symbol_lookup(self, client: Any) -> None:
        """Passing target_symbol='EGFR' should auto-lookup target FASTA."""
        payload = {
            "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
            "target_symbol": "EGFR",
        }
        response = client.post("/api/v1/predict-affinity", json=payload)
        assert response.status_code == 200

    def test_backward_compatible_affinity_endpoint(self, client: Any) -> None:
        """POST /api/predict-affinity should also succeed."""
        payload = {
            "smiles": "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O",
            "target_symbol": "COX2",
        }
        response = client.post("/api/predict-affinity", json=payload)
        assert response.status_code == 200

    def test_invalid_fasta_rejected(self, client: Any) -> None:
        """Invalid target FASTA sequence should return HTTP 400."""
        payload = {
            "smiles": "CC(=O)O",
            "target_fasta": "INVALID_PROTEIN_SEQUENCE_123",
        }
        response = client.post("/api/v1/predict-affinity", json=payload)
        assert response.status_code == 400

    def test_caching_behavior(self, client: Any) -> None:
        """Repeated affinity prediction should return cached response."""
        payload = {
            "smiles": "CC(=O)O",
            "target_symbol": "DRD2",
        }
        res1 = client.post("/api/v1/predict-affinity", json=payload)
        assert res1.status_code == 200

        res2 = client.post("/api/v1/predict-affinity", json=payload)
        assert res2.status_code == 200
        assert res1.get_json() == res2.get_json()

    def test_response_schema_dataclass(self) -> None:
        """BindingAffinityResponse schema dataclass to_dict conversion."""
        resp = BindingAffinityResponse(
            protein={"length": 100},
            molecule={"smiles": "CC(=O)O"},
            interaction={"compatibility_score": 0.9},
            prediction={"affinity_score": 8.0},
            summary="Test summary",
        )
        d = resp.to_dict()
        assert d["protein"]["length"] == 100
        assert d["summary"] == "Test summary"

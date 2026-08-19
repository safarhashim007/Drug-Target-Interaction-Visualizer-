"""
Tests for Version 3.1 — ADMET Machine Learning Property Prediction.

Covers:
- Feature engineering pipeline (descriptors + Morgan fingerprints)
- Data preprocessing & vector scaling
- Centralized model loader system (load, get, unload, fallback)
- ADMET property predictors (Solubility, BBB, HIA, Ames, hERG, Bioavailability)
- Trained ML model integration & fallback heuristics
- Deterministic scientific ADMET summary generation
- Unified inference pipeline (predict_admet)
- API endpoint POST /api/v1/predict-admet & /api/predict-admet
- Caching behavior and error handling
"""

from typing import Any
from unittest.mock import MagicMock, patch

import numpy as np
import pytest
from rdkit import Chem  # type: ignore

from ai.admet import (
    generate_admet_summary,
    predict_ames,
    predict_bbb,
    predict_bioavailability,
    predict_herg,
    predict_hia,
    predict_solubility,
)
from ai.feature_engineering import (
    extract_features,
    extract_features_from_smiles,
    get_feature_names,
)
from ai.inference import predict_admet
from ai.model_loader import (
    clear_loaded_models,
    get_model,
    load_model,
    unload_model,
)
from ai.preprocessing import preprocess_feature_vector
from schemas.admet import ADMETResponse


class TestFeatureEngineeringAndPreprocessing:
    """Tests for feature engineering and preprocessing pipeline."""

    def test_feature_extraction(self) -> None:
        """extract_features should return 1D NumPy array of length 1034 (10 descriptors + 1024 fp bits)."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        feats = extract_features(mol)
        assert isinstance(feats, np.ndarray)
        assert feats.shape == (1034,)
        assert feats.dtype == np.float64

    def test_get_feature_names(self) -> None:
        """get_feature_names should return 1034 feature names."""
        names = get_feature_names()
        assert len(names) == 1034
        assert names[0] == "mw"
        assert names[10] == "fp_bit_0"

    def test_extract_features_from_smiles(self) -> None:
        """extract_features_from_smiles should extract features directly."""
        feats = extract_features_from_smiles("CC(=O)O")
        assert feats.shape == (1034,)

    def test_extract_features_invalid_smiles_raises(self) -> None:
        """Invalid SMILES in extract_features_from_smiles should raise ValueError."""
        with pytest.raises(ValueError):
            extract_features_from_smiles("INVALID_SMILES")

    def test_preprocess_feature_vector_reshaping(self) -> None:
        """preprocess_feature_vector should reshape 1D array to 2D (1, num_features)."""
        raw = np.ones((1034,), dtype=np.float64)
        processed = preprocess_feature_vector(raw)
        assert processed.shape == (1, 1034)

    def test_preprocess_feature_vector_scaler(self) -> None:
        """scaler.transform should be applied if provided."""
        raw = np.ones((1, 1034), dtype=np.float64)
        mock_scaler = MagicMock()
        mock_scaler.transform.return_value = raw * 2.0
        result = preprocess_feature_vector(raw, scaler=mock_scaler)
        assert np.array_equal(result, raw * 2.0)


class TestModelLoaderSystem:
    """Tests for centralized thread-safe model loader system."""

    def setup_method(self) -> None:
        """Clear model cache before each test."""
        clear_loaded_models()

    def test_load_missing_model_returns_none(self) -> None:
        """Loading non-existent model name should return None gracefully."""
        model = load_model("non_existent_model_123")
        assert model is None

    @patch("os.path.exists")
    @patch("ai.model_loader.joblib")
    def test_load_joblib_model(self, mock_joblib: MagicMock, mock_exists: MagicMock) -> None:
        """Joblib model should be loaded and cached."""
        mock_exists.side_effect = lambda path: path.endswith(".joblib")
        mock_model = MagicMock()
        mock_joblib.load.return_value = mock_model

        loaded = load_model("solubility")
        assert loaded == mock_model
        cached = get_model("solubility")
        assert cached == mock_model

    @patch("os.path.exists")
    @patch("builtins.open", new_callable=MagicMock)
    @patch("pickle.load")
    def test_load_pickle_model(
        self, mock_pickle_load: MagicMock, mock_open: MagicMock, mock_exists: MagicMock
    ) -> None:
        """Pickle model should be loaded when joblib is absent or fails."""
        mock_exists.side_effect = lambda path: path.endswith(".pkl")
        mock_model = MagicMock()
        mock_pickle_load.return_value = mock_model

        loaded = load_model("bbb")
        assert loaded == mock_model

    @patch("os.path.exists")
    def test_load_joblib_failure_continues_to_pickle(self, mock_exists: MagicMock) -> None:
        """Failed joblib load should be logged and continue."""
        mock_exists.side_effect = lambda path: path.endswith(".joblib")
        with patch("ai.model_loader.joblib") as mock_joblib:
            mock_joblib.load.side_effect = Exception("Corrupt joblib file")
            loaded = load_model("hia")
            assert loaded is None

    def test_unload_model(self) -> None:
        """unload_model should remove cached model entry."""
        with patch("ai.model_loader._loaded_models", {"dummy": MagicMock()}):
            assert unload_model("dummy") is True
            assert unload_model("dummy") is False


class TestADMETPredictors:
    """Tests for ADMET property predictors and fallback heuristics."""

    def test_predict_solubility_esol_fallback(self) -> None:
        """Solubility ESOL fallback should calculate valid LogS."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        feats = extract_features(mol)
        res = predict_solubility(mol, feats)
        assert "logs" in res
        assert "confidence" in res
        assert isinstance(res["logs"], float)

    def test_predict_solubility_with_mock_model(self) -> None:
        """Solubility prediction using mock ML model."""
        mock_model = MagicMock()
        mock_model.predict.return_value = np.array([-1.85])

        with patch("ai.admet.get_model", return_value=mock_model):
            mol = Chem.MolFromSmiles("CC(=O)O")
            feats = extract_features(mol)
            res = predict_solubility(mol, feats)
            assert res["logs"] == -1.85

    def test_predict_solubility_model_failure_fallback(self) -> None:
        """Failing ML model predict method should fall back to ESOL equation."""
        mock_model = MagicMock()
        mock_model.predict.side_effect = Exception("Model runtime error")

        with patch("ai.admet.get_model", return_value=mock_model):
            mol = Chem.MolFromSmiles("CC(=O)O")
            feats = extract_features(mol)
            res = predict_solubility(mol, feats)
            assert isinstance(res["logs"], float)

    def test_predict_bbb_heuristic(self) -> None:
        """BBB permeability prediction should return BBB+ or BBB-."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        feats = extract_features(mol)
        res = predict_bbb(mol, feats)
        assert res["prediction"] in ("BBB+", "BBB-")
        assert 0.0 <= res["confidence"] <= 1.0

    def test_predict_hia_heuristic(self) -> None:
        """HIA absorption prediction should return High, Medium, or Low."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        feats = extract_features(mol)
        res = predict_hia(mol, feats)
        assert res["prediction"] in ("High", "Medium", "Low")

    def test_predict_hia_with_mock_model(self) -> None:
        """HIA prediction using mock ML model."""
        mock_model = MagicMock()
        mock_model.predict.return_value = np.array(["High"])

        with patch("ai.admet.get_model", return_value=mock_model):
            mol = Chem.MolFromSmiles("CC(=O)O")
            feats = extract_features(mol)
            res = predict_hia(mol, feats)
            assert res["prediction"] == "High"

    def test_predict_ames_structural_alert(self) -> None:
        """Ames mutagenicity should detect structural alerts or return Non-toxic."""
        mol_toxic = Chem.MolFromSmiles("O=[N+]([O-])C1=CC=CC=C1")  # Nitrobenzene
        feats_toxic = extract_features(mol_toxic)
        res_toxic = predict_ames(mol_toxic, feats_toxic)
        assert res_toxic["prediction"] == "Toxic"

        mol_safe = Chem.MolFromSmiles("CC(=O)O")
        feats_safe = extract_features(mol_safe)
        res_safe = predict_ames(mol_safe, feats_safe)
        assert res_safe["prediction"] == "Non-toxic"

    def test_predict_ames_with_mock_model(self) -> None:
        """Ames prediction using mock ML model."""
        mock_model = MagicMock()
        mock_model.predict_proba.return_value = np.array([[0.8, 0.2]])

        with patch("ai.admet.get_model", return_value=mock_model):
            mol = Chem.MolFromSmiles("CC(=O)O")
            feats = extract_features(mol)
            res = predict_ames(mol, feats)
            assert res["prediction"] == "Non-toxic"

    def test_predict_herg_heuristic(self) -> None:
        """hERG prediction should evaluate basic nitrogen and hydrophobic bulk."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        feats = extract_features(mol)
        res = predict_herg(mol, feats)
        assert res["prediction"] in ("Risk", "No Risk")

    def test_predict_herg_with_mock_model(self) -> None:
        """hERG prediction using mock ML model."""
        mock_model = MagicMock()
        mock_model.predict.return_value = np.array(["Risk"])

        with patch("ai.admet.get_model", return_value=mock_model):
            mol = Chem.MolFromSmiles("CC(=O)O")
            feats = extract_features(mol)
            res = predict_herg(mol, feats)
            assert res["prediction"] == "Risk"

    def test_predict_bioavailability_heuristic(self) -> None:
        """Bioavailability percentage should return integer between 0 and 100."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        feats = extract_features(mol)
        res = predict_bioavailability(mol, feats)
        assert 0 <= res["percentage"] <= 100

    def test_predict_bioavailability_with_mock_model(self) -> None:
        """Bioavailability prediction using mock ML model."""
        mock_model = MagicMock()
        mock_model.predict.return_value = np.array([75.0])

        with patch("ai.admet.get_model", return_value=mock_model):
            mol = Chem.MolFromSmiles("CC(=O)O")
            feats = extract_features(mol)
            res = predict_bioavailability(mol, feats)
            assert res["percentage"] == 75

    def test_predict_bbb_low_score_fallback(self) -> None:
        """BBB fallback should return BBB- when criteria score < 3."""
        # Molecule with large MW, high TPSA, high HBD
        mol = Chem.MolFromSmiles("O=C(O)C1=CC=CC=C1O.O=C(O)C1=CC=CC=C1O.O=C(O)C1=CC=CC=C1O")
        feats = extract_features(mol)
        with patch("ai.admet.get_model", return_value=None):
            res = predict_bbb(mol, feats)
            assert res["prediction"] == "BBB-"

    def test_predict_hia_medium_and_low(self) -> None:
        """HIA fallback for medium and low TPSA molecules."""
        # TPSA between 140 and 180 -> Medium
        mol_med = Chem.MolFromSmiles("NC(=O)NO.NC(=O)NO.NC(=O)NO.NC(=O)NO")
        feats_med = extract_features(mol_med)
        res_med = predict_hia(mol_med, feats_med)
        assert res_med["prediction"] in ("Medium", "Low")

        # TPSA > 180 -> Low
        mol_low = Chem.MolFromSmiles("NC(=O)NO.NC(=O)NO.NC(=O)NO.NC(=O)NO.NC(=O)NO.NC(=O)NO")
        feats_low = extract_features(mol_low)
        res_low = predict_hia(mol_low, feats_low)
        assert res_low["prediction"] == "Low"

    def test_predict_bioavailability_violations(self) -> None:
        """Bioavailability fallback with 1 and 2+ violations."""
        # Large molecule with violations
        mol = Chem.MolFromSmiles("CCCCCCCCCCCCCC(=O)O.CCCCCCCCCCCCCC(=O)O")
        feats = extract_features(mol)
        res = predict_bioavailability(mol, feats)
        assert res["percentage"] <= 65

    def test_mock_ml_models_no_predict_proba(self) -> None:
        """ML models without predict_proba method."""
        mock_bbb = MagicMock(spec=["predict"])
        mock_bbb.predict.return_value = ["BBB+"]

        mock_ames = MagicMock(spec=["predict"])
        mock_ames.predict.return_value = ["Toxic"]

        mock_herg = MagicMock(spec=["predict"])
        mock_herg.predict.return_value = ["Risk"]

        with patch("ai.admet.get_model") as mock_get:
            mock_get.side_effect = lambda name: {
                "bbb": mock_bbb,
                "ames": mock_ames,
                "herg": mock_herg,
            }.get(name)
            mol = Chem.MolFromSmiles("CC(=O)O")
            feats = extract_features(mol)

            assert predict_bbb(mol, feats)["prediction"] == "BBB+"
            assert predict_ames(mol, feats)["prediction"] == "Toxic"
            assert predict_herg(mol, feats)["prediction"] == "Risk"


class TestADMETSummaryGenerator:
    """Tests for deterministic ADMET risk summary generator."""

    def test_admet_summary_generation_all_branches(self) -> None:
        """ADMET summary should synthesize prediction values into factual sentences across all branch conditions."""
        preds1: Any = {
            "solubility": {"logs": -2.3, "confidence": 0.94},
            "bbb": {"prediction": "BBB-", "confidence": 0.91},
            "hia": {"prediction": "High", "confidence": 0.89},
            "ames": {"prediction": "Non-toxic", "confidence": 0.93},
            "herg": {"prediction": "No Risk", "confidence": 0.90},
            "bioavailability": {"percentage": 82, "confidence": 0.88},
        }
        s1 = generate_admet_summary(preds1)
        assert "high predicted intestinal absorption and favorable aqueous solubility" in s1
        assert "Blood-brain barrier permeability is predicted to be low" in s1
        assert "No significant cardiotoxicity risk" in s1

        # Low solubility, BBB+, Ames toxic
        preds2: Any = {
            "solubility": {"logs": -5.1, "confidence": 0.94},
            "bbb": {"prediction": "BBB+", "confidence": 0.91},
            "hia": {"prediction": "High", "confidence": 0.89},
            "ames": {"prediction": "Toxic", "confidence": 0.93},
            "herg": {"prediction": "No Risk", "confidence": 0.90},
            "bioavailability": {"percentage": 65, "confidence": 0.88},
        }
        s2 = generate_admet_summary(preds2)
        assert "despite moderate aqueous solubility" in s2
        assert "Blood-brain barrier permeability is predicted to be high" in s2
        assert "mutagenicity alert" in s2

        # Low HIA, hERG risk
        preds3: Any = {
            "solubility": {"logs": -4.5, "confidence": 0.90},
            "bbb": {"prediction": "BBB-", "confidence": 0.85},
            "hia": {"prediction": "Low", "confidence": 0.85},
            "ames": {"prediction": "Non-toxic", "confidence": 0.90},
            "herg": {"prediction": "Risk", "confidence": 0.85},
            "bioavailability": {"percentage": 35, "confidence": 0.78},
        }
        s3 = generate_admet_summary(preds3)
        assert "Intestinal absorption is predicted to be low" in s3
        assert "hERG potassium channel inhibition risk" in s3


class TestADMETInferencePipeline:
    """Tests for unified predict_admet pipeline."""

    def test_predict_admet_aspirin(self) -> None:
        """predict_admet should return complete predictions and summary payload."""
        result = predict_admet("CC(=O)OC1=CC=CC=C1C(=O)O")
        assert "predictions" in result
        assert "summary" in result
        assert result["provenance"]["status"] == "exploratory_nonvalidated"
        assert "synthetic" in result["provenance"]["artifacts"]["solubility"]["data_origin"].lower()

        preds = result["predictions"]
        assert "solubility" in preds
        assert "bbb" in preds
        assert "hia" in preds
        assert "ames" in preds
        assert "herg" in preds
        assert "bioavailability" in preds


class TestADMETAPIEndpoint:
    """Tests for POST /api/v1/predict-admet API endpoint."""

    def test_valid_admet_prediction_request(self, client: Any) -> None:
        """POST /api/v1/predict-admet should return 200 with valid ADMET payload."""
        payload = {"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"}
        response = client.post("/api/v1/predict-admet", json=payload)
        assert response.status_code == 200

        data = response.get_json()
        assert "predictions" in data
        assert "summary" in data
        assert data["predictions"]["hia"]["prediction"] == "High"
        assert data["predictions"]["solubility"]["classification"] in ("Soluble", "Highly soluble")
        assert data["predictions"]["bbb"]["classification"] in ("Penetrant", "Non-penetrant")
        assert data["predictions"]["ames"]["classification"] in ("Mutagenic", "Non-mutagenic")

    def test_backward_compatible_admet_endpoint(self, client: Any) -> None:
        """POST /api/predict-admet should also succeed."""
        payload = {"smiles": "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O"}  # Ibuprofen
        response = client.post("/api/predict-admet", json=payload)
        assert response.status_code == 200

    def test_invalid_smiles_rejected(self, client: Any) -> None:
        """Invalid SMILES string should return HTTP 400."""
        payload = {"smiles": "INVALID_SMILES_123"}
        response = client.post("/api/v1/predict-admet", json=payload)
        assert response.status_code == 400

    def test_caching_behavior(self, client: Any) -> None:
        """Repeated SMILES prediction should return cached response."""
        payload = {"smiles": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"}  # Caffeine
        res1 = client.post("/api/v1/predict-admet", json=payload)
        assert res1.status_code == 200

        res2 = client.post("/api/v1/predict-admet", json=payload)
        assert res2.status_code == 200
        assert res1.get_json() == res2.get_json()

    def test_admet_response_schema(self) -> None:
        """ADMETResponse schema dataclass to_dict conversion."""
        resp = ADMETResponse(predictions={"solubility": {"logs": -2.0}}, summary="Test summary")
        d = resp.to_dict()
        assert d["predictions"]["solubility"]["logs"] == -2.0
        assert d["summary"] == "Test summary"

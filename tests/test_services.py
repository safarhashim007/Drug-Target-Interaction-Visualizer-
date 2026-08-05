"""
Service layer unit tests for PubChem, descriptors, and visualization services.
"""

from unittest.mock import MagicMock, patch

import pytest
import requests
from rdkit import Chem  # type: ignore

from services import descriptor_service, pubchem_service, visualization_service
from utils.exceptions import (
    InvalidCompoundError,
    PubChemUnavailableError,
    RDKitCalculationError,
    VisualizationError,
)


class TestPubChemServiceMocked:
    """Mocked unit tests for PubChem external HTTP service."""

    @patch("services.pubchem_service._get_session")
    def test_lookup_compound_success(self, mock_get_session: MagicMock) -> None:
        """Successful compound lookup should return compound property dict."""
        pubchem_service.global_cache.clear()

        mock_session = MagicMock()
        mock_get_session.return_value = mock_session

        # Mock property response
        mock_prop_resp = MagicMock()
        mock_prop_resp.status_code = 200
        mock_prop_resp.json.return_value = {
            "PropertyTable": {
                "Properties": [
                    {
                        "Title": "Test Compound",
                        "CanonicalSMILES": "CCO",
                        "MolecularWeight": 46.07,
                        "XLogP": -0.1,
                        "TPSA": 20.2,
                        "HBondDonorCount": 1,
                        "HBondAcceptorCount": 1,
                        "RotatableBondCount": 0,
                    }
                ]
            }
        }

        # Mock CID response
        mock_cid_resp = MagicMock()
        mock_cid_resp.status_code = 200
        mock_cid_resp.json.return_value = {"IdentifierList": {"CID": [702]}}

        mock_session.get.side_effect = [mock_prop_resp, mock_cid_resp]

        result = pubchem_service.lookup_compound("EthanolTestUniqueKey")
        assert result["name"] == "Test Compound"
        assert result["smiles"] == "CCO"
        assert result["cid"] == 702
        assert result["mw"] == 46.07

    @patch("services.pubchem_service._get_session")
    def test_lookup_compound_404_raises_invalid_compound(self, mock_get_session: MagicMock) -> None:
        """PubChem 404 response should raise InvalidCompoundError."""
        pubchem_service.global_cache.clear()

        mock_session = MagicMock()
        mock_get_session.return_value = mock_session

        mock_resp = MagicMock()
        mock_resp.status_code = 404
        mock_session.get.return_value = mock_resp

        with pytest.raises(InvalidCompoundError):
            pubchem_service.lookup_compound("NonExistentChemicalX99")

    @patch("services.pubchem_service._get_session")
    def test_lookup_compound_http_error_raises_unavailable(
        self, mock_get_session: MagicMock
    ) -> None:
        """PubChem HTTP server error should raise PubChemUnavailableError."""
        pubchem_service.global_cache.clear()

        mock_session = MagicMock()
        mock_get_session.return_value = mock_session

        mock_resp = MagicMock()
        mock_resp.status_code = 500
        mock_resp.raise_for_status.side_effect = requests.exceptions.HTTPError("Server Error 500")
        mock_session.get.return_value = mock_resp

        with pytest.raises(PubChemUnavailableError):
            pubchem_service.lookup_compound("ServerFailQuery")

    @patch("services.pubchem_service._get_session")
    def test_fetch_3d_sdf_success(self, mock_get_session: MagicMock) -> None:
        """Successful 3D SDF fetch should return text."""
        mock_session = MagicMock()
        mock_get_session.return_value = mock_session

        mock_resp = MagicMock()
        mock_resp.status_code = 200
        mock_resp.text = "$$$$\nMock SDF Data\n$$$$"
        mock_session.get.return_value = mock_resp

        sdf_text = pubchem_service.fetch_3d_sdf("702")
        assert "Mock SDF Data" in sdf_text

    @patch("services.pubchem_service._get_session")
    def test_fetch_3d_sdf_404_raises_invalid_compound(self, mock_get_session: MagicMock) -> None:
        """SDF 404 response should raise InvalidCompoundError."""
        mock_session = MagicMock()
        mock_get_session.return_value = mock_session

        mock_resp = MagicMock()
        mock_resp.status_code = 404
        mock_session.get.return_value = mock_resp

        with pytest.raises(InvalidCompoundError):
            pubchem_service.fetch_3d_sdf("9999999999")

    @patch("services.pubchem_service._get_session")
    def test_get_compound_name_title_and_formula(self, mock_get_session: MagicMock) -> None:
        """Title lookup should return PubChem title, or fallback to formula."""
        mock_session = MagicMock()
        mock_get_session.return_value = mock_session

        # Case 1: PubChem returns title
        mock_resp = MagicMock()
        mock_resp.status_code = 200
        mock_resp.json.return_value = {"PropertyTable": {"Properties": [{"Title": "Aspirin"}]}}
        mock_session.get.return_value = mock_resp

        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        title = pubchem_service.get_compound_name("CC(=O)OC1=CC=CC=C1C(=O)O", mol)
        assert title == "Aspirin"

        # Case 2: PubChem fails -> formula fallback
        mock_session.get.side_effect = Exception("Network error")
        title_fallback = pubchem_service.get_compound_name("CC(=O)OC1=CC=CC=C1C(=O)O", mol)
        assert "Compound (C9H8O4)" in title_fallback or "Compound" in title_fallback


class TestVisualizationService:
    """Tests for molecular visualization service."""

    def test_generate_2d_svg(self) -> None:
        """2D SVG generation should return valid XML/SVG markup."""
        mol = Chem.MolFromSmiles("CCO")
        svg = visualization_service.generate_2d_svg(mol)
        assert "<svg" in svg
        assert "</svg>" in svg

    @patch("rdkit.Chem.Draw.rdMolDraw2D.MolDraw2DSVG")
    def test_generate_2d_svg_error(self, mock_drawer: MagicMock) -> None:
        """SVG generation failure should raise VisualizationError."""
        mock_drawer.side_effect = Exception("Draw error")
        mol = Chem.MolFromSmiles("CCO")
        with pytest.raises(VisualizationError):
            visualization_service.generate_2d_svg(mol)

    def test_generate_3d_molblock(self) -> None:
        """3D MolBlock generation should return V2000 text block."""
        mol = Chem.MolFromSmiles("CCO")
        molblock = visualization_service.generate_3d_molblock(mol)
        assert molblock is not None
        assert "V2000" in molblock or "END" in molblock

    @patch("rdkit.Chem.AllChem.EmbedMolecule")
    def test_generate_3d_molblock_embed_failure(self, mock_embed: MagicMock) -> None:
        """Embedding failure should return None gracefully."""
        mock_embed.return_value = -1  # RDKit failed embedding code
        mol = Chem.MolFromSmiles("CCO")
        molblock = visualization_service.generate_3d_molblock(mol)
        assert molblock is None


class TestDescriptorServiceErrorHandling:
    """Tests for descriptor calculation error handling."""

    @patch("rdkit.Chem.Descriptors.MolWt")
    def test_calculate_descriptors_failure(self, mock_mw: MagicMock) -> None:
        """Descriptor calculation exception should raise RDKitCalculationError."""
        mock_mw.side_effect = Exception("MolWt exception")
        mol = Chem.MolFromSmiles("CCO")
        with pytest.raises(RDKitCalculationError):
            descriptor_service.calculate_descriptors(mol)

"""
RDKit descriptor service tests.

Tests molecular descriptor calculations with known molecules
to validate correct property ranges.
"""

import pytest
from rdkit import Chem  # type: ignore

from services.descriptor_service import calculate_descriptors, parse_smiles
from utils.exceptions import InvalidSmilesError


class TestParseSmiles:
    """Tests for SMILES parsing."""

    def test_valid_aspirin_smiles(self) -> None:
        """Valid aspirin SMILES should return a Mol object."""
        mol = parse_smiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        assert mol is not None

    def test_valid_caffeine_smiles(self) -> None:
        """Valid caffeine SMILES should return a Mol object."""
        mol = parse_smiles("CN1C=NC2=C1C(=O)N(C(=O)N2C)C")
        assert mol is not None

    def test_valid_ethanol_smiles(self) -> None:
        """Simple ethanol SMILES should parse correctly."""
        mol = parse_smiles("CCO")
        assert mol is not None

    def test_invalid_smiles_raises_error(self) -> None:
        """Invalid SMILES should raise InvalidSmilesError."""
        with pytest.raises(InvalidSmilesError):
            parse_smiles("NOT_A_REAL_SMILES")

    def test_empty_smiles_raises_error(self) -> None:
        """Empty string as SMILES should raise InvalidSmilesError."""
        with pytest.raises(InvalidSmilesError):
            parse_smiles("")


class TestCalculateDescriptors:
    """Tests for molecular descriptor calculations."""

    def test_aspirin_descriptors(self) -> None:
        """Aspirin descriptors should be within expected ranges."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        desc = calculate_descriptors(mol)

        assert 170 < desc["mw"] < 190
        assert 0.5 < desc["logp"] < 2.5
        assert desc["hbd"] >= 1
        assert desc["hba"] >= 3
        assert desc["tpsa"] > 0
        assert 0 < desc["rot_bonds"] <= 5
        assert 0.3 < desc["qed"] < 0.8
        assert desc["rings"] >= 1
        assert desc["aromatic_rings"] >= 1
        assert 0 <= desc["fsp3"] <= 1
        assert desc["complexity"] > 0

    def test_caffeine_descriptors(self) -> None:
        """Caffeine descriptors should be within expected ranges."""
        mol = Chem.MolFromSmiles("CN1C=NC2=C1C(=O)N(C(=O)N2C)C")
        desc = calculate_descriptors(mol)

        assert 190 < desc["mw"] < 200
        assert desc["rings"] >= 2
        assert desc["hba"] >= 3
        assert desc["qed"] > 0

    def test_simple_methane_descriptors(self) -> None:
        """Methane (simplest molecule) should calculate without error."""
        mol = Chem.MolFromSmiles("C")
        desc = calculate_descriptors(mol)

        assert desc["mw"] > 0
        assert desc["rings"] == 0
        assert desc["aromatic_rings"] == 0
        assert desc["fsp3"] == 1.0

    def test_descriptor_keys_complete(self) -> None:
        """All 11 expected descriptor keys should be present."""
        mol = Chem.MolFromSmiles("CCO")
        desc = calculate_descriptors(mol)

        expected_keys = [
            "mw",
            "logp",
            "hbd",
            "hba",
            "tpsa",
            "rot_bonds",
            "qed",
            "rings",
            "aromatic_rings",
            "fsp3",
            "complexity",
        ]
        for key in expected_keys:
            assert key in desc, f"Missing descriptor key: {key}"

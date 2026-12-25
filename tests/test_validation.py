"""
Input validation tests.

Tests all validators with valid, invalid, edge-case, boundary, and payload size inputs.
"""

import pytest

from api.validation import (
    validate_cid,
    validate_payload_size,
    validate_search_query,
    validate_smiles,
)
from utils.exceptions import ValidationError


class TestValidateSearchQuery:
    """Tests for search query validation."""

    def test_valid_query(self) -> None:
        """Normal query should pass validation."""
        result = validate_search_query("Aspirin")
        assert result == "Aspirin"

    def test_strips_whitespace(self) -> None:
        """Leading/trailing whitespace should be stripped."""
        result = validate_search_query("  Aspirin  ")
        assert result == "Aspirin"

    def test_empty_string_raises(self) -> None:
        """Empty string should raise ValidationError."""
        with pytest.raises(ValidationError):
            validate_search_query("")

    def test_none_raises(self) -> None:
        """None should raise ValidationError."""
        with pytest.raises(ValidationError):
            validate_search_query(None)

    def test_whitespace_only_raises(self) -> None:
        """Whitespace-only string should raise ValidationError."""
        with pytest.raises(ValidationError):
            validate_search_query("   ")

    def test_too_long_raises(self) -> None:
        """Query exceeding max length should raise ValidationError."""
        with pytest.raises(ValidationError, match="too long"):
            validate_search_query("A" * 1000)

    def test_smiles_characters_allowed(self) -> None:
        """SMILES structural characters should be allowed in queries."""
        result = validate_search_query("CC(=O)OC1=CC=CC=C1C(=O)O")
        assert "CC(=O)" in result


class TestValidateSmiles:
    """Tests for SMILES string validation."""

    def test_valid_smiles(self) -> None:
        """Valid SMILES should pass."""
        result = validate_smiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        assert result == "CC(=O)OC1=CC=CC=C1C(=O)O"

    def test_strips_whitespace(self) -> None:
        """SMILES should be stripped of whitespace."""
        result = validate_smiles("  CCO  ")
        assert result == "CCO"

    def test_empty_raises(self) -> None:
        """Empty SMILES should raise ValidationError."""
        with pytest.raises(ValidationError):
            validate_smiles("")

    def test_none_raises(self) -> None:
        """None should raise ValidationError."""
        with pytest.raises(ValidationError):
            validate_smiles(None)

    def test_too_long_raises(self) -> None:
        """SMILES exceeding max length should raise ValidationError."""
        with pytest.raises(ValidationError, match="too long"):
            validate_smiles("C" * 3000)


class TestValidateCid:
    """Tests for CID validation."""

    def test_valid_cid(self) -> None:
        """Numeric CID should pass."""
        result = validate_cid("2244")
        assert result == "2244"

    def test_strips_whitespace(self) -> None:
        """CID should be stripped of whitespace."""
        result = validate_cid("  2244  ")
        assert result == "2244"

    def test_empty_raises(self) -> None:
        """Empty CID should raise ValidationError."""
        with pytest.raises(ValidationError):
            validate_cid("")

    def test_none_raises(self) -> None:
        """None should raise ValidationError."""
        with pytest.raises(ValidationError):
            validate_cid(None)

    def test_non_numeric_raises(self) -> None:
        """Non-numeric CID should raise ValidationError."""
        with pytest.raises(ValidationError, match="numeric"):
            validate_cid("abc")

    def test_mixed_alphanumeric_raises(self) -> None:
        """Mixed alphanumeric CID should raise ValidationError."""
        with pytest.raises(ValidationError, match="numeric"):
            validate_cid("123abc")

    def test_too_long_raises(self) -> None:
        """CID exceeding max length should raise ValidationError."""
        with pytest.raises(ValidationError, match="too long"):
            validate_cid("1" * 100)


class TestValidatePayloadSize:
    """Tests for request payload size validation."""

    def test_valid_size_passes(self) -> None:
        """Normal payload size should pass."""
        validate_payload_size(1024)

    def test_none_passes(self) -> None:
        """None content length should pass."""
        validate_payload_size(None)

    def test_excessive_size_raises(self) -> None:
        """Payload size exceeding limit should raise ValidationError."""
        with pytest.raises(ValidationError, match="payload exceeds"):
            validate_payload_size(10 * 1024 * 1024)


def test_compound_name_resolution(monkeypatch):
    from services import pubchem_service

    monkeypatch.setattr(pubchem_service, "lookup_compound", lambda _: {"smiles": "CCO"})
    assert validate_smiles("ethanol") == "CCO"


def test_compound_name_resolution_missing(monkeypatch):
    from services import pubchem_service
    from utils.exceptions import InvalidCompoundError

    def missing(query):
        raise InvalidCompoundError(query)

    monkeypatch.setattr(pubchem_service, "lookup_compound", missing)
    with pytest.raises(ValidationError, match="unresolvable"):
        validate_smiles("not-a-compound")


def test_compound_resolution_unavailable(monkeypatch):
    from services import pubchem_service
    from utils.exceptions import PubChemUnavailableError

    def unavailable(query):
        raise PubChemUnavailableError("offline test")

    monkeypatch.setattr(pubchem_service, "lookup_compound", unavailable)
    with pytest.raises(ValidationError, match="unresolvable"):
        validate_smiles("ethanol")

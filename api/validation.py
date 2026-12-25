"""
Input and request validation for API endpoints.

Validates search queries, SMILES strings, CID values, and payload sizes
before they reach the service layer.
"""

from typing import Optional

from config import Config
from utils.exceptions import ValidationError


def validate_search_query(query: Optional[str]) -> str:
    """
    Validate a compound search query string.

    Args:
        query: Raw query string from request params.

    Returns:
        Stripped, validated query string.

    Raises:
        ValidationError: If query is empty or exceeds max length.
    """
    if not query or not query.strip():
        raise ValidationError("No query provided")

    cleaned = query.strip()

    if len(cleaned) > Config.MAX_QUERY_LENGTH:
        raise ValidationError(f"Query too long (max {Config.MAX_QUERY_LENGTH} characters)")

    return cleaned


def validate_smiles(smiles: Optional[str]) -> str:
    """
    Validate a SMILES string input or resolve a compound name to canonical SMILES.

    Args:
        smiles: Raw SMILES string or compound name from request body.

    Returns:
        Stripped, validated, canonical SMILES string.

    Raises:
        ValidationError: If input is empty, exceeds max length, or cannot be resolved/parsed.
    """
    if not smiles or not smiles.strip():
        raise ValidationError("No SMILES provided")

    cleaned = smiles.strip()

    if len(cleaned) > Config.MAX_SMILES_LENGTH:
        raise ValidationError(f"SMILES too long (max {Config.MAX_SMILES_LENGTH} characters)")

    from services import descriptor_service, pubchem_service
    from utils.exceptions import InvalidCompoundError, InvalidSmilesError, PubChemUnavailableError

    try:
        descriptor_service.parse_smiles(cleaned)
        return cleaned
    except InvalidSmilesError:
        # If not a valid SMILES string, attempt to resolve as compound name
        try:
            pubchem_data = pubchem_service.lookup_compound(cleaned)
            if pubchem_data and "smiles" in pubchem_data and pubchem_data["smiles"]:
                resolved_smiles = pubchem_data["smiles"]
                descriptor_service.parse_smiles(resolved_smiles)
                return resolved_smiles
        except (InvalidCompoundError, InvalidSmilesError, PubChemUnavailableError) as exc:
            raise ValidationError(
                f"Invalid SMILES or unresolvable compound name: '{cleaned}'. "
                "Please provide a valid SMILES string or compound name."
            ) from exc

        raise ValidationError(
            f"Invalid SMILES or unresolvable compound name: '{cleaned}'. "
            "Please provide a valid SMILES string or compound name."
        )


def validate_cid(cid: Optional[str]) -> str:
    """
    Validate a PubChem Compound ID (CID).

    Args:
        cid: Raw CID string from request params.

    Returns:
        Stripped, validated CID string.

    Raises:
        ValidationError: If CID is empty, too long, or not numeric.
    """
    if not cid or not cid.strip():
        raise ValidationError("No CID provided")

    cleaned = cid.strip()

    if len(cleaned) > Config.MAX_CID_LENGTH:
        raise ValidationError(f"CID too long (max {Config.MAX_CID_LENGTH} characters)")

    if not cleaned.isdigit():
        raise ValidationError("CID must be a numeric value")

    return cleaned


def validate_payload_size(content_length: Optional[int]) -> None:
    """
    Validate request HTTP payload content length.

    Args:
        content_length: Content-Length header integer value.

    Raises:
        ValidationError: If payload exceeds MAX_PAYLOAD_SIZE config.
    """
    if content_length is not None and content_length > Config.MAX_PAYLOAD_SIZE:
        raise ValidationError(
            f"Request payload exceeds maximum allowed size ({Config.MAX_PAYLOAD_SIZE} bytes)"
        )


def validate_target_fasta(fasta_input: Optional[str]) -> str:
    """
    Validate a protein FASTA sequence input.

    Args:
        fasta_input: Raw FASTA string or protein sequence.

    Returns:
        Stripped, validated FASTA string.

    Raises:
        ValidationError: If FASTA is empty, too long, or invalid protein sequence.
    """
    if not fasta_input or not fasta_input.strip():
        raise ValidationError("No target FASTA sequence provided")

    cleaned = fasta_input.strip()
    if len(cleaned) > 20000:
        raise ValidationError("Target FASTA sequence too long (max 20000 characters)")

    from ai.protein import parse_fasta, validate_protein_sequence

    _, seq = parse_fasta(cleaned)
    if not validate_protein_sequence(seq):
        raise ValidationError(
            "Invalid target protein sequence. Must contain at least 5 standard amino acid characters."
        )

    return cleaned

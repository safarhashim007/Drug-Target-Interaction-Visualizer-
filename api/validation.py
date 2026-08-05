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
    Validate a SMILES string input.

    Args:
        smiles: Raw SMILES string from request body.

    Returns:
        Stripped, validated SMILES string.

    Raises:
        ValidationError: If SMILES is empty or exceeds max length.
    """
    if not smiles or not smiles.strip():
        raise ValidationError("No SMILES provided")

    cleaned = smiles.strip()

    if len(cleaned) > Config.MAX_SMILES_LENGTH:
        raise ValidationError(f"SMILES too long (max {Config.MAX_SMILES_LENGTH} characters)")

    return cleaned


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

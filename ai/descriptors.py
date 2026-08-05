"""
AI package descriptor analysis module.

Provides standardized molecular property descriptor extraction for AI feature vectors.
"""

from typing import Any, Dict, cast

from services.descriptor_service import calculate_descriptors as _calc_desc
from services.descriptor_service import parse_smiles as _parse_smiles


def parse_smiles(smiles: str) -> Any:
    """Parse SMILES string into RDKit Mol object."""
    return _parse_smiles(smiles)


def get_descriptors(mol: Any) -> Dict[str, Any]:
    """Extract complete dictionary of physicochemical descriptors."""
    return cast(Dict[str, Any], _calc_desc(mol))

"""
Cheminformatics functional group detection engine using SMARTS pattern matching.

Detects common chemical functional groups including alcohols, phenols, amines,
amides, esters, ethers, ketones, aldehydes, carboxylic acids, halogens, and aromatic rings.
"""

from typing import Any, Dict, List

from rdkit import Chem  # type: ignore

from utils.logger import get_logger, log_structured
from utils.profiler import profile_function

logger = get_logger(__name__)

# Standard SMARTS pattern mapping for target chemical functional groups
FUNCTIONAL_GROUP_PATTERNS: Dict[str, str] = {
    "Alcohol": "[CX4][OX2H]",
    "Phenol": "c[OX2H]",
    "Amine": "[NX3;H2,H1;!$(N[C,S,P]=O)]",
    "Amide": "[NX3][CX3](=[OX1])",
    "Ester": "[CX3](=[OX1])[OX2H0][#6]",
    "Ether": "[OD2]([#6])[#6]",
    "Ketone": "[#6][CX3](=[OX1])[#6]",
    "Aldehyde": "[CX3H1](=O)",
    "Carboxylic Acid": "[CX3](=O)[OX2H1]",
    "Halogen": "[F,Cl,Br,I]",
    "Aromatic Ring": "a1aaaaa1",
}

# Compiled SMARTS Mol objects cache
_smarts_cache: Dict[str, Any] = {}


def _get_smarts_mol(name: str, pattern: str) -> Any:
    """Lazily compile and cache SMARTS Mol objects."""
    if name not in _smarts_cache:
        mol = Chem.MolFromSmarts(pattern)
        _smarts_cache[name] = mol
    return _smarts_cache[name]


@profile_function(operation="detect_functional_groups")
def detect_functional_groups(mol: Any) -> List[str]:
    """
    Detect functional groups present in a molecule via SMARTS substructure matching.

    Args:
        mol: RDKit Mol object.

    Returns:
        List of detected functional group names.
    """
    detected: List[str] = []
    for name, pattern in FUNCTIONAL_GROUP_PATTERNS.items():
        smarts_mol = _get_smarts_mol(name, pattern)
        if smarts_mol is not None and mol.HasSubstructMatch(smarts_mol):
            detected.append(name)

    log_structured(logger, 10, "Functional groups detected", count=len(detected), groups=detected)
    return detected

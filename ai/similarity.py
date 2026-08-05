"""
Molecular similarity engine using RDKit Morgan (ECFP4) fingerprints and Tanimoto metrics.

Provides fingerprint generation, pairwise similarity comparison, and bulk reference compound searching.
"""

from typing import Any, Dict, List, Tuple

from rdkit import (
    Chem,  # type: ignore
    DataStructs,  # type: ignore
)
from rdkit.Chem import rdMolDescriptors  # type: ignore

from utils.logger import get_logger, log_structured
from utils.profiler import profile_function

logger = get_logger(__name__)

# Reference compounds dictionary (Name → SMILES)
REFERENCE_COMPOUNDS: Dict[str, str] = {
    "Aspirin": "CC(=O)OC1=CC=CC=C1C(=O)O",
    "Ibuprofen": "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O",
    "Paracetamol": "CC(=O)NC1=CC=C(O)C=C1",
    "Caffeine": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    "Metformin": "CN(C)C(=N)N=C(N)N",
    "Penicillin G": "CC1(C(N2C(S1)C(C2=O)NC(=O)CC3=CC=CC=C3)C(=O)O)C",
}

# Pre-computed fingerprints for reference compounds
_reference_fps: List[Tuple[str, Any]] = []


def _init_reference_fingerprints() -> List[Tuple[str, Any]]:
    """Lazily compute and cache reference compound fingerprints."""
    global _reference_fps
    if not _reference_fps:
        fps = []
        for name, smiles in REFERENCE_COMPOUNDS.items():
            mol = Chem.MolFromSmiles(smiles)
            if mol is not None:
                fp = generate_fingerprint(mol)
                fps.append((name, fp))
        _reference_fps = fps
    return _reference_fps


def generate_fingerprint(mol: Any, radius: int = 2, n_bits: int = 2048) -> Any:
    """
    Generate Morgan (ECFP4) bit vector fingerprint for a molecule.

    Args:
        mol: RDKit Mol object.
        radius: Morgan fingerprint radius (2 = ECFP4).
        n_bits: Bit vector size.

    Returns:
        RDKit ExplicitBitVect.
    """
    return rdMolDescriptors.GetMorganFingerprintAsBitVect(mol, radius=radius, nBits=n_bits)


def tanimoto_similarity(fp1: Any, fp2: Any) -> float:
    """
    Calculate Tanimoto similarity coefficient between two fingerprints.

    Args:
        fp1: First bit vector fingerprint.
        fp2: Second bit vector fingerprint.

    Returns:
        Tanimoto similarity score between 0.0 and 1.0.
    """
    return float(DataStructs.TanimotoSimilarity(fp1, fp2))


def bulk_similarity(query_fp: Any, ref_fps: List[Tuple[str, Any]]) -> List[Dict[str, Any]]:
    """
    Calculate Tanimoto similarity against a collection of reference fingerprints.

    Args:
        query_fp: Query molecule fingerprint.
        ref_fps: List of (compound_name, fingerprint) tuples.

    Returns:
        List of dicts {"name": str, "score": float} sorted descending by score.
    """
    results: List[Dict[str, Any]] = []
    for name, ref_fp in ref_fps:
        score = round(tanimoto_similarity(query_fp, ref_fp), 2)
        results.append({"name": name, "score": score})

    results.sort(key=lambda item: item["score"], reverse=True)
    return results


@profile_function(operation="search_reference_similarity")
def search_reference_similarity(mol: Any) -> List[Dict[str, Any]]:
    """
    Compute similarity score for a query molecule against all built-in reference compounds.

    Args:
        mol: RDKit Mol object.

    Returns:
        Sorted list of dicts: [{"name": "Aspirin", "score": 0.82}, ...]
    """
    query_fp = generate_fingerprint(mol)
    ref_fps = _init_reference_fingerprints()
    similarity_list = bulk_similarity(query_fp, ref_fps)

    log_structured(
        logger,
        10,
        "Bulk similarity search complete",
        count=len(similarity_list),
        top_match=similarity_list[0]["name"] if similarity_list else None,
    )
    return similarity_list

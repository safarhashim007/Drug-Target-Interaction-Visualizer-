"""
Feature engineering pipeline for ADMET property prediction.

Extracts standardized feature vectors combining physicochemical descriptors
(MW, LogP, TPSA, HBA, HBD, Rotatable Bonds, Rings, Aromatic Rings, Fsp3, QED)
and Morgan (ECFP4) 1024-bit fingerprint bit vectors into a 2D NumPy array.
"""

from typing import Any, List, cast

import numpy as np
from rdkit import Chem  # type: ignore
from rdkit.Chem import QED, Descriptors, rdMolDescriptors  # type: ignore

from utils.logger import get_logger
from utils.profiler import profile_function

logger = get_logger(__name__)

# List of numeric descriptor feature names
DESCRIPTOR_NAMES: List[str] = [
    "mw",
    "logp",
    "tpsa",
    "hba",
    "hbd",
    "rot_bonds",
    "rings",
    "aromatic_rings",
    "fsp3",
    "qed",
]

# Total Morgan fingerprint bit count for ML feature vector
MORGAN_NUM_BITS: int = 1024


def get_feature_names() -> List[str]:
    """Return ordered list of feature column names."""
    fp_names = [f"fp_bit_{i}" for i in range(MORGAN_NUM_BITS)]
    return DESCRIPTOR_NAMES + fp_names


@profile_function(operation="extract_features")
def extract_features(mol: Any) -> np.ndarray:
    """
    Extract a standardized 1D NumPy feature vector from an RDKit Mol object.

    Args:
        mol: RDKit Mol object.

    Returns:
        1D float64 NumPy array containing descriptors followed by Morgan fingerprint bits.
    """
    mw = float(Descriptors.MolWt(mol))  # type: ignore
    logp = float(Descriptors.MolLogP(mol))  # type: ignore
    tpsa = float(Descriptors.TPSA(mol))  # type: ignore
    hba = int(Descriptors.NumHAcceptors(mol))  # type: ignore
    hbd = int(Descriptors.NumHDonors(mol))  # type: ignore
    rot_bonds = int(Descriptors.NumRotatableBonds(mol))  # type: ignore
    rings = int(rdMolDescriptors.CalcNumRings(mol))  # type: ignore
    aromatic_rings = int(rdMolDescriptors.CalcNumAromaticRings(mol))  # type: ignore
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))  # type: ignore
    qed_score = float(QED.qed(mol))  # type: ignore

    desc_vector = [
        mw,
        logp,
        tpsa,
        float(hba),
        float(hbd),
        float(rot_bonds),
        float(rings),
        float(aromatic_rings),
        fsp3,
        qed_score,
    ]

    # Generate 1024-bit Morgan (ECFP4) fingerprint bit array
    fp = rdMolDescriptors.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=MORGAN_NUM_BITS)
    fp_bits = np.zeros((MORGAN_NUM_BITS,), dtype=np.float64)
    for bit_idx in fp.GetOnBits():
        fp_bits[bit_idx] = 1.0

    feature_vector = np.concatenate([desc_vector, fp_bits], dtype=np.float64)
    return feature_vector


def extract_features_from_smiles(smiles: str) -> np.ndarray:
    """Convenience helper to extract feature vector directly from SMILES string."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES string: {smiles}")
    return cast(np.ndarray, extract_features(mol))

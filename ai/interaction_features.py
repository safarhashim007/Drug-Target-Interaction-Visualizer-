"""
Drug-Target Interaction feature engineering module.

Combines small-molecule drug feature vectors (descriptors + Morgan ECFP4 fingerprints),
protein target descriptors, dense protein sequence embeddings, and physicochemical
compatibility metrics into a unified feature vector for binding affinity prediction.
"""

from typing import Any

import numpy as np

from ai.feature_engineering import extract_features as extract_drug_features
from ai.protein import analyze_protein
from ai.protein_embeddings import generate_protein_embedding
from utils.logger import get_logger
from utils.profiler import profile_function

logger = get_logger(__name__)


@profile_function(operation="extract_interaction_features")
def extract_interaction_features(mol: Any, sequence: str) -> np.ndarray:
    """
    Generate unified drug-target interaction feature vector.

    Args:
        mol: RDKit Mol object.
        sequence: Validated protein amino acid sequence string.

    Returns:
        1D float64 NumPy array ready for ML inference models.
    """
    # 1. Drug feature vector (1034 dimensions)
    drug_vec = extract_drug_features(mol)

    # 2. Protein descriptors vector (6 dimensions)
    p_info = analyze_protein(sequence)
    protein_desc = np.array(
        [
            float(p_info["length"]),
            float(p_info["mw"]),
            float(p_info["isoelectric_point"]),
            float(p_info["hydrophobicity"]),
            float(p_info["aromaticity"]),
            float(p_info["net_charge_ph7"]),
        ],
        dtype=np.float64,
    )

    # 3. Protein sequence embedding vector (128 dimensions)
    protein_emb = generate_protein_embedding(sequence, embedding_dim=128)

    # 4. Physicochemical compatibility cross-features (4 dimensions)
    # LogP vs Hydrophobicity compatibility score
    logp = drug_vec[1]
    gravy = p_info["hydrophobicity"]
    hydrophobic_match = float((logp > 2.0 and gravy > 0.0) or (logp < 1.0 and gravy < 0.0))

    # Charge complementarity estimate
    hbd = drug_vec[4]
    hba = drug_vec[3]
    net_charge = p_info["net_charge_ph7"]
    charge_complement = float(
        (hbd > 2 and net_charge < 0) or (hba > 2 and net_charge > 0) or (net_charge == 0)
    )

    # Molecular weight ratio
    mw_ratio = float(drug_vec[0]) / max(1.0, float(p_info["mw"]))

    compatibility_features = np.array(
        [hydrophobic_match, charge_complement, mw_ratio, logp * gravy], dtype=np.float64
    )

    # Concatenate into unified 1D interaction vector (1034 + 6 + 128 + 4 = 1172 dims)
    interaction_vector = np.concatenate(
        [drug_vec, protein_desc, protein_emb, compatibility_features], dtype=np.float64
    )
    return interaction_vector

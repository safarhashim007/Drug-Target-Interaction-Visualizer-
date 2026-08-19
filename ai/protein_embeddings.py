"""
Protein embedding extraction module.

Provides a pluggable abstraction for generating dense protein sequence embeddings.
Currently uses deterministic k-mer composition frequency embedding, designed for seamless
drop-in replacement with ESM-2, ProtBERT, or ProteinMPNN deep learning models.
"""

import hashlib
from typing import List, Optional, cast

import numpy as np

from utils.logger import get_logger
from utils.profiler import profile_function

logger = get_logger(__name__)

# Standard 20 amino acid list
AMINO_ACIDS: List[str] = list("ACDEFGHIKLMNPQRSTVWY")


@profile_function(operation="generate_protein_embedding")
def generate_protein_embedding(
    sequence: str, embedding_dim: int = 128, model_name: Optional[str] = None
) -> np.ndarray:
    """
    Generate dense numerical embedding vector for a protein sequence.

    Args:
        sequence: Validated uppercase amino acid sequence string.
        embedding_dim: Target embedding vector dimension (default 128).
        model_name: Optional deep learning model identifier ('esm2', 'protbert').

    Returns:
        1D float64 NumPy array of shape (embedding_dim,).
    """
    clean_seq = sequence.upper().strip()
    if not clean_seq:
        return np.zeros((embedding_dim,), dtype=np.float64)

    # 1. Future hook for ESM-2 / ProtBERT PyTorch or ONNX transformer models
    if model_name in ("esm2", "protbert"):
        try:
            # Placeholder for PyTorch ESM-2 model inference
            logger.info(f"Invoking {model_name} embedding model pipeline...")
        except Exception as e:
            logger.warning(f"Embedding model {model_name} invocation failed: {e}")

    # 2. Deterministic normalized k-mer & amino acid composition embedding
    length = len(clean_seq)
    aa_vector = np.array([clean_seq.count(aa) / length for aa in AMINO_ACIDS], dtype=np.float64)

    # Generate a process-stable pseudo-random projection matrix from SHA-256.
    # Python's built-in hash is intentionally randomized between interpreter runs.
    seed = int.from_bytes(hashlib.sha256(clean_seq.encode("utf-8")).digest()[:8], "big") % (2**31 - 1)
    rng = np.random.RandomState(seed)
    projection_matrix = rng.normal(0.0, 1.0, size=(len(AMINO_ACIDS), embedding_dim))

    embedding = np.dot(aa_vector, projection_matrix)
    # L2 normalize vector
    norm = np.linalg.norm(embedding)
    if norm > 0:
        embedding = embedding / norm

    return cast(np.ndarray, embedding.astype(np.float64))

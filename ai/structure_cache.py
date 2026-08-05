"""
Structure and docking cache manager.

Provides high-level caching wrappers around global_cache for 3D protein structures,
prepared receptor PDBQTs, generated 3D ligand conformers, and docking pose results.
"""

from typing import Any, Dict, Optional

from repository.cache_repository import global_cache
from utils.logger import get_logger

logger = get_logger(__name__)


def get_cached_structure(target_symbol: str) -> Optional[str]:
    """Retrieve cached raw PDB/mmCIF text for a target symbol."""
    key = f"pdb:{target_symbol.strip().upper()}"
    val = global_cache.get(key)
    return str(val) if isinstance(val, str) else None


def set_cached_structure(target_symbol: str, pdb_text: str) -> None:
    """Cache raw PDB text for a target symbol."""
    key = f"pdb:{target_symbol.strip().upper()}"
    global_cache.set(key, pdb_text, ttl=86400)  # 24 hour TTL


def get_cached_docking(smiles: str, target_symbol: str) -> Optional[Dict[str, Any]]:
    """Retrieve cached docking result dictionary."""
    key = f"dock:{smiles}:{target_symbol.strip().upper()}"
    val = global_cache.get(key)
    return val if isinstance(val, dict) else None


def set_cached_docking(smiles: str, target_symbol: str, result: Dict[str, Any]) -> None:
    """Cache complete docking result dictionary."""
    key = f"dock:{smiles}:{target_symbol.strip().upper()}"
    global_cache.set(key, result, ttl=3600)  # 1 hour TTL

"""
Cache repository interface protocol.

Defines the contract for caching backends (Redis, In-Memory, Hybrid).
"""

from typing import Any, Dict, Optional, Protocol, runtime_checkable


@runtime_checkable
class ICacheRepository(Protocol):
    """Abstract protocol for key-value caching repositories."""

    def get(self, key: str) -> Optional[Any]:
        """
        Retrieve a value from the cache by key.

        Args:
            key: Cache key string.

        Returns:
            Cached object if present and unexpired; None otherwise.
        """
        ...

    def set(self, key: str, value: Any, ttl: Optional[int] = None) -> None:
        """
        Store a value in the cache.

        Args:
            key: Cache key string.
            value: Value object to cache (must be JSON serializable or string/bytes).
            ttl: Time-to-live in seconds.
        """
        ...

    def delete(self, key: str) -> bool:
        """
        Delete a key from the cache.

        Args:
            key: Cache key string to remove.

        Returns:
            True if key was deleted, False if not found.
        """
        ...

    def clear(self) -> None:
        """Clear all keys from the cache."""
        ...

    def is_healthy(self) -> bool:
        """
        Check if the cache backend connection is healthy.

        Returns:
            True if healthy and operational; False otherwise.
        """
        ...

    def get_metrics(self) -> Dict[str, Any]:
        """
        Get hit/miss metric statistics for the cache repository.

        Returns:
            Dict containing 'hits', 'misses', and 'hit_ratio'.
        """
        ...

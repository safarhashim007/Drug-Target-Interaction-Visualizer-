"""
Utility helper functions and classes for the Drug-Target Interaction Visualizer.

Includes a thread-safe TTL cache with generic typing and helper functions.
"""

import threading
import time
from typing import Dict, Generic, Optional, Tuple, TypeVar

K = TypeVar("K")
V = TypeVar("V")


class TTLCache(Generic[K, V]):
    """
    Thread-safe in-memory cache with per-key time-to-live expiration.

    Used to cache PubChem compound lookups and reduce redundant external API calls.
    """

    def __init__(self, default_ttl: int = 300, max_size: int = 500) -> None:
        """
        Args:
            default_ttl: Default time-to-live in seconds for cached entries.
            max_size: Maximum number of entries before oldest are evicted.
        """
        self._store: Dict[K, Tuple[V, float]] = {}
        self._default_ttl: int = default_ttl
        self._max_size: int = max_size
        self._lock: threading.Lock = threading.Lock()

    def get(self, key: K) -> Optional[V]:
        """
        Retrieve a cached value if it exists and has not expired.

        Returns None if the key is missing or expired.
        """
        with self._lock:
            entry = self._store.get(key)
            if entry is None:
                return None
            value, expires_at = entry
            if time.time() > expires_at:
                del self._store[key]
                return None
            return value

    def set(self, key: K, value: V, ttl: Optional[int] = None) -> None:
        """
        Store a value in the cache with optional custom TTL.

        Args:
            key: Cache key.
            value: Value to cache.
            ttl: Time-to-live in seconds. Uses default_ttl if None.
        """
        actual_ttl = ttl if ttl is not None else self._default_ttl
        with self._lock:
            if len(self._store) >= self._max_size and key not in self._store:
                oldest_key = min(self._store, key=lambda k: self._store[k][1])
                del self._store[oldest_key]
            self._store[key] = (value, time.time() + actual_ttl)

    def clear(self) -> None:
        """Remove all cached entries."""
        with self._lock:
            self._store.clear()

    def __len__(self) -> int:
        """Return current size of non-expired cache entries."""
        with self._lock:
            return len(self._store)

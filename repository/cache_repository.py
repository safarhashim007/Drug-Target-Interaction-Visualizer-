"""
Cache repository implementations.

Includes:
- InMemoryCacheRepository: Process-local TTL cache
- RedisCacheRepository: Redis-backed distributed cache
- HybridCacheRepository: Production cache with automatic fallback to local memory
  if Redis is unavailable or fails connection.
"""

import json
import threading
from typing import Any, Dict, Optional

import redis

from config import Config
from interfaces.cache import ICacheRepository
from utils.helpers import TTLCache
from utils.logger import get_logger, log_structured

logger = get_logger(__name__)


class InMemoryCacheRepository(ICacheRepository):
    """Process-local in-memory TTL cache implementation."""

    def __init__(self, default_ttl: int = 300, max_size: int = 500) -> None:
        self._cache: TTLCache[str, Any] = TTLCache(default_ttl=default_ttl, max_size=max_size)
        self._default_ttl: int = default_ttl
        self._hits: int = 0
        self._misses: int = 0
        self._lock: threading.Lock = threading.Lock()

    def get(self, key: str) -> Optional[Any]:
        val = self._cache.get(key)
        with self._lock:
            if val is not None:
                self._hits += 1
            else:
                self._misses += 1
        return val

    def set(self, key: str, value: Any, ttl: Optional[int] = None) -> None:
        if value is None:
            return
        actual_ttl = ttl if ttl is not None else self._default_ttl
        self._cache.set(key, value, ttl=actual_ttl)

    def delete(self, key: str) -> bool:
        with self._cache._lock:
            if key in self._cache._store:
                del self._cache._store[key]
                return True
        return False

    def clear(self) -> None:
        self._cache.clear()

    def is_healthy(self) -> bool:
        return True

    def get_metrics(self) -> Dict[str, Any]:
        with self._lock:
            total = self._hits + self._misses
            ratio = round(self._hits / total, 4) if total > 0 else 0.0
            return {
                "hits": self._hits,
                "misses": self._misses,
                "hit_ratio": ratio,
                "backend": "memory",
            }


class RedisCacheRepository(ICacheRepository):
    """Redis-backed distributed caching repository."""

    def __init__(
        self,
        redis_url: str = Config.REDIS_URL,
        default_ttl: int = Config.PUBCHEM_CACHE_TTL,
        socket_timeout: float = Config.REDIS_SOCKET_TIMEOUT,
    ) -> None:
        self._default_ttl: int = default_ttl
        self._hits: int = 0
        self._misses: int = 0
        self._lock: threading.Lock = threading.Lock()
        self._client: redis.Redis = redis.Redis.from_url(redis_url, socket_timeout=socket_timeout)

    def get(self, key: str) -> Optional[Any]:
        try:
            raw = self._client.get(key)
            with self._lock:
                if raw is not None:
                    self._hits += 1
                    text_data = raw.decode("utf-8") if isinstance(raw, bytes) else raw
                    return json.loads(text_data)
                self._misses += 1
            return None
        except Exception as e:
            log_structured(logger, 30, "Redis get operation failed", key=key, error=str(e))
            raise

    def set(self, key: str, value: Any, ttl: Optional[int] = None) -> None:
        if value is None:
            return
        actual_ttl = ttl if ttl is not None else self._default_ttl
        try:
            payload = json.dumps(value)
            self._client.setex(key, actual_ttl, payload)
        except Exception as e:
            log_structured(logger, 30, "Redis set operation failed", key=key, error=str(e))
            raise

    def delete(self, key: str) -> bool:
        try:
            result = self._client.delete(key)
            return bool(result > 0)
        except Exception as e:
            log_structured(logger, 30, "Redis delete operation failed", key=key, error=str(e))
            raise

    def clear(self) -> None:
        try:
            self._client.flushdb()
        except Exception as e:
            log_structured(logger, 30, "Redis clear operation failed", error=str(e))
            raise

    def is_healthy(self) -> bool:
        try:
            return bool(self._client.ping())
        except Exception:
            return False

    def get_metrics(self) -> Dict[str, Any]:
        with self._lock:
            total = self._hits + self._misses
            ratio = round(self._hits / total, 4) if total > 0 else 0.0
            return {
                "hits": self._hits,
                "misses": self._misses,
                "hit_ratio": ratio,
                "backend": "redis",
            }


class HybridCacheRepository(ICacheRepository):
    """
    Resilient cache repository.

    Tries Redis first. If Redis is disabled, offline, or raises a connection error,
    it falls back seamlessly to the in-memory cache backend.
    """

    def __init__(self) -> None:
        self.memory_backend = InMemoryCacheRepository()
        self.redis_backend: Optional[RedisCacheRepository] = None

        if Config.REDIS_ENABLED:
            try:
                r = RedisCacheRepository()
                if r.is_healthy():
                    self.redis_backend = r
                    log_structured(logger, 20, "Redis cache connected successfully")
                else:
                    log_structured(logger, 30, "Redis ping failed — using in-memory fallback")
            except Exception as e:
                log_structured(
                    logger,
                    30,
                    "Redis initialization failed — using in-memory fallback",
                    error=str(e),
                )

    def get(self, key: str) -> Optional[Any]:
        if self.redis_backend:
            try:
                val = self.redis_backend.get(key)
                if val is not None:
                    return val
            except Exception as e:
                log_structured(
                    logger, 30, "Redis get failed — falling back to memory", error=str(e)
                )
                self.redis_backend = None

        return self.memory_backend.get(key)

    def set(self, key: str, value: Any, ttl: Optional[int] = None) -> None:
        if value is None:
            return

        if self.redis_backend:
            try:
                self.redis_backend.set(key, value, ttl=ttl)
            except Exception as e:
                log_structured(
                    logger, 30, "Redis set failed — falling back to memory", error=str(e)
                )
                self.redis_backend = None

        self.memory_backend.set(key, value, ttl=ttl)

    def delete(self, key: str) -> bool:
        res = False
        if self.redis_backend:
            try:
                res = self.redis_backend.delete(key)
            except Exception:
                self.redis_backend = None
        mem_res = self.memory_backend.delete(key)
        return res or mem_res

    def clear(self) -> None:
        if self.redis_backend:
            try:
                self.redis_backend.clear()
            except Exception:
                self.redis_backend = None
        self.memory_backend.clear()

    def is_healthy(self) -> bool:
        if self.redis_backend:
            return self.redis_backend.is_healthy()
        return self.memory_backend.is_healthy()

    def get_metrics(self) -> Dict[str, Any]:
        if self.redis_backend:
            try:
                m = self.redis_backend.get_metrics()
                m["fallback_active"] = False
                return m
            except Exception:
                pass
        m = self.memory_backend.get_metrics()
        m["fallback_active"] = True
        return m


# Global cache instance for the application
global_cache: ICacheRepository = HybridCacheRepository()

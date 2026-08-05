"""
Tests for v2.4 Performance and Observability features:
- Redis Cache & local fallback
- Prometheus Metrics endpoint GET /metrics
- Performance Profiler & reports
- OpenTelemetry tracer integration
"""

from typing import Any
from unittest.mock import MagicMock, patch

import pytest

from repository.cache_repository import (
    HybridCacheRepository,
    InMemoryCacheRepository,
    RedisCacheRepository,
)
from utils.profiler import ProfileContext, get_performance_report, global_profiler, profile_function
from utils.tracer import get_current_span_id, get_current_trace_id, init_tracer


class TestCacheRepositoriesAndFallback:
    """Tests for in-memory, Redis, and Hybrid cache fallback mechanism."""

    def test_in_memory_repository(self) -> None:
        """InMemoryCacheRepository hit/miss and metrics tracking."""
        repo = InMemoryCacheRepository(default_ttl=60)
        assert repo.get("k1") is None
        repo.set("k1", {"data": 123})
        assert repo.get("k1") == {"data": 123}
        assert repo.delete("k1") is True
        assert repo.get("k1") is None
        assert repo.delete("k1") is False

        metrics = repo.get_metrics()
        assert metrics["hits"] == 1
        assert metrics["misses"] == 2
        assert metrics["backend"] == "memory"
        assert repo.is_healthy() is True

    @patch("redis.Redis.from_url")
    def test_redis_repository_all_methods(self, mock_from_url: MagicMock) -> None:
        """RedisCacheRepository operations: get, set, delete, clear, metrics."""
        mock_client = MagicMock()
        mock_from_url.return_value = mock_client
        mock_client.get.return_value = b'{"name": "Aspirin"}'
        mock_client.ping.return_value = True
        mock_client.delete.return_value = 1

        redis_repo = RedisCacheRepository()
        assert redis_repo.is_healthy() is True
        assert redis_repo.get("compound:aspirin") == {"name": "Aspirin"}

        redis_repo.set("compound:aspirin", {"name": "Aspirin"})
        mock_client.setex.assert_called_once()

        assert redis_repo.delete("compound:aspirin") is True
        redis_repo.clear()
        mock_client.flushdb.assert_called_once()

        m = redis_repo.get_metrics()
        assert m["hits"] == 1
        assert m["backend"] == "redis"

    @patch("redis.Redis.from_url")
    def test_redis_repository_exceptions_handled(self, mock_from_url: MagicMock) -> None:
        """RedisCacheRepository should raise on failure."""
        mock_client = MagicMock()
        mock_from_url.return_value = mock_client
        mock_client.ping.side_effect = Exception("Connection refused")
        mock_client.get.side_effect = Exception("Redis error")
        mock_client.setex.side_effect = Exception("Redis error")
        mock_client.delete.side_effect = Exception("Redis error")
        mock_client.flushdb.side_effect = Exception("Redis error")

        redis_repo = RedisCacheRepository()
        assert redis_repo.is_healthy() is False
        with pytest.raises(Exception, match="Redis error"):
            redis_repo.get("k")
        with pytest.raises(Exception, match="Redis error"):
            redis_repo.set("k", "v")
        with pytest.raises(Exception, match="Redis error"):
            redis_repo.delete("k")
        with pytest.raises(Exception, match="Redis error"):
            redis_repo.clear()

    @patch("repository.cache_repository.RedisCacheRepository")
    def test_hybrid_fallback_on_redis_failure(self, mock_redis_cls: MagicMock) -> None:
        """HybridCacheRepository should fall back to memory if Redis fails."""
        mock_redis_inst = MagicMock()
        mock_redis_cls.return_value = mock_redis_inst
        mock_redis_inst.is_healthy.return_value = False
        mock_redis_inst.get.side_effect = Exception("Redis connection refused")
        mock_redis_inst.set.side_effect = Exception("Redis connection refused")
        mock_redis_inst.delete.side_effect = Exception("Redis connection refused")

        hybrid = HybridCacheRepository()
        hybrid.set("test_key", "test_val")
        assert hybrid.get("test_key") == "test_val"

        metrics = hybrid.get_metrics()
        assert metrics["fallback_active"] is True
        assert hybrid.delete("test_key") is True
        hybrid.clear()

    @patch("config.Config.REDIS_ENABLED", True)
    @patch("repository.cache_repository.RedisCacheRepository")
    def test_hybrid_cache_primary_redis(self, mock_redis_cls: MagicMock) -> None:
        """HybridCacheRepository primary Redis operations."""
        mock_redis_inst = MagicMock()
        mock_redis_cls.return_value = mock_redis_inst
        mock_redis_inst.is_healthy.return_value = True
        mock_redis_inst.get.return_value = "val"
        mock_redis_inst.delete.return_value = True
        mock_redis_inst.get_metrics.return_value = {
            "hits": 10,
            "misses": 2,
            "hit_ratio": 0.8333,
            "backend": "redis",
        }

        hybrid = HybridCacheRepository()
        assert hybrid.is_healthy() is True
        assert hybrid.get("k") == "val"
        hybrid.set("k", "v")
        assert hybrid.delete("k") is True
        hybrid.clear()
        metrics = hybrid.get_metrics()
        assert metrics["backend"] == "redis"
        assert metrics["fallback_active"] is False


class TestMetricsEndpoint:
    """Tests for GET /metrics Prometheus endpoint."""

    def test_get_metrics_returns_prometheus_text(self, client: Any) -> None:
        """GET /metrics should return 200 with Prometheus text format."""
        resp = client.get("/metrics")
        assert resp.status_code == 200
        assert b"dtv_http_requests_total" in resp.data or b"process_" in resp.data


class TestProfilingUtilities:
    """Tests for performance profiler utilities."""

    def test_profile_context(self) -> None:
        """ProfileContext should record timing measurement."""
        global_profiler.clear()
        with ProfileContext("test_operation"):
            _ = sum(i for i in range(100))

        report = get_performance_report()
        assert "test_operation" in report
        assert report["test_operation"]["count"] == 1
        assert "avg_ms" in report["test_operation"]

    def test_profile_function_decorator(self) -> None:
        """profile_function decorator should record execution duration."""
        global_profiler.clear()

        @profile_function(operation="decorated_test_op")
        def dummy_func() -> int:
            return 42

        result = dummy_func()
        assert result == 42

        report = get_performance_report()
        assert "decorated_test_op" in report


class TestTracerHelpers:
    """Tests for OpenTelemetry tracer context helpers."""

    def test_tracer_context_helpers(self) -> None:
        """Tracer helpers should return string or None safely."""
        tid = get_current_trace_id()
        sid = get_current_span_id()
        assert tid is None or isinstance(tid, str)
        assert sid is None or isinstance(sid, str)

    def test_init_tracer(self, app: Any) -> None:
        """init_tracer should run without error."""
        init_tracer(app)

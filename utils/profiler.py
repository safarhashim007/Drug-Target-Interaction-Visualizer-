"""
Performance profiling utilities.

Measures execution duration for descriptor calculation, SVG generation,
target lookup, and SDF downloads.
"""

import functools
import threading
import time
from typing import Any, Callable, Dict, List, Optional

from utils.logger import get_logger, log_structured
from utils.metrics import PUBCHEM_LATENCY, RDKIT_LATENCY

logger = get_logger(__name__)


class ProfilerStore:
    """Thread-safe in-memory timing profile storage."""

    def __init__(self) -> None:
        self._timings: Dict[str, List[float]] = {}
        self._lock = threading.Lock()

    def record(self, operation: str, duration_seconds: float) -> None:
        with self._lock:
            if operation not in self._timings:
                self._timings[operation] = []
            self._timings[operation].append(round(duration_seconds, 6))

    def get_report(self) -> Dict[str, Any]:
        with self._lock:
            report: Dict[str, Any] = {}
            for op, times in self._timings.items():
                if not times:
                    continue
                sorted_t = sorted(times)
                count = len(sorted_t)
                avg_t = round(sum(sorted_t) / count, 6)
                p95_idx = max(0, int(count * 0.95) - 1)
                p95_t = sorted_t[p95_idx]
                report[op] = {
                    "count": count,
                    "avg_ms": round(avg_t * 1000, 2),
                    "min_ms": round(min(sorted_t) * 1000, 2),
                    "max_ms": round(max(sorted_t) * 1000, 2),
                    "p95_ms": round(p95_t * 1000, 2),
                }
            return report

    def clear(self) -> None:
        with self._lock:
            self._timings.clear()


global_profiler = ProfilerStore()


class ProfileContext:
    """Context manager for timing code blocks."""

    def __init__(self, operation: str, is_pubchem: bool = False) -> None:
        self.operation = operation
        self.is_pubchem = is_pubchem
        self.start_time: float = 0.0

    def __enter__(self) -> "ProfileContext":
        self.start_time = time.time()
        return self

    def __exit__(self, exc_type: Any, exc_val: Any, exc_tb: Any) -> None:
        elapsed = time.time() - self.start_time
        global_profiler.record(self.operation, elapsed)

        if self.is_pubchem:
            PUBCHEM_LATENCY.labels(operation=self.operation).observe(elapsed)
        else:
            RDKIT_LATENCY.labels(operation=self.operation).observe(elapsed)

        log_structured(
            logger,
            10,
            "Profiling measurement",
            operation=self.operation,
            duration_ms=round(elapsed * 1000, 2),
        )


def profile_function(
    operation: Optional[str] = None, is_pubchem: bool = False
) -> Callable[..., Any]:
    """Decorator for profiling function duration."""

    def decorator(func: Callable[..., Any]) -> Callable[..., Any]:
        op_name = operation or func.__name__

        @functools.wraps(func)
        def wrapper(*args: Any, **kwargs: Any) -> Any:
            with ProfileContext(op_name, is_pubchem=is_pubchem):
                return func(*args, **kwargs)

        return wrapper

    return decorator


def get_performance_report() -> Dict[str, Any]:
    """Retrieve global performance profiling report dict."""
    return global_profiler.get_report()

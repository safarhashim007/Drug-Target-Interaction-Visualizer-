"""
Structured logging module for the Drug-Target Interaction Visualizer.

Provides structured key-value log formatters and logger factories with
support for metadata context (query, cid, endpoint, status_code, elapsed_time).
"""

import json
import logging
import sys
import time
from typing import Any, Dict, Final

_DATE_FORMAT: Final[str] = "%Y-%m-%d %H:%M:%S"
_configured: bool = False


class StructuredFormatter(logging.Formatter):
    """Custom logging formatter that outputs log records with structured metadata."""

    def format(self, record: logging.LogRecord) -> str:
        """Format log record with timestamp, level, logger name, message, and extra fields."""
        log_data: Dict[str, Any] = {
            "timestamp": time.strftime(_DATE_FORMAT, time.localtime(record.created)),
            "level": record.levelname,
            "logger": record.name,
            "message": record.getMessage(),
        }

        # Extract OpenTelemetry trace context if available
        try:
            from utils.tracer import get_current_span_id, get_current_trace_id

            tid = get_current_trace_id()
            sid = get_current_span_id()
            if tid:
                log_data["trace_id"] = tid
            if sid:
                log_data["span_id"] = sid
        except Exception:
            pass

        # Include structured extra fields if present
        extra_data = getattr(record, "extra_fields", None)
        if isinstance(extra_data, dict):
            filtered_extra = {
                k: v
                for k, v in extra_data.items()
                if k not in ("password", "secret", "token", "authorization")
            }
            log_data.update(filtered_extra)

        if record.exc_info:
            log_data["exception"] = self.formatException(record.exc_info)

        # Standard console-readable text representation or JSON
        if getattr(record, "json_mode", False):
            return json.dumps(log_data)

        # Key-Value structured format for standard console readability
        base_msg = f"{log_data['timestamp']} [{log_data['level']}] {log_data['logger']}: {log_data['message']}"
        extra_kv = [
            f"{k}={v}"
            for k, v in log_data.items()
            if k not in ("timestamp", "level", "logger", "message", "exception")
        ]
        if extra_kv:
            base_msg += f" | {', '.join(extra_kv)}"
        if "exception" in log_data:
            base_msg += f"\n{log_data['exception']}"
        return base_msg


def _configure_root_logger(level: str = "INFO") -> None:
    """Configure root logger with structured formatter once."""
    global _configured
    if _configured:
        return

    numeric_level = getattr(logging, level.upper(), logging.INFO)

    handler = logging.StreamHandler(sys.stdout)
    handler.setFormatter(StructuredFormatter())

    root = logging.getLogger()
    root.setLevel(numeric_level)

    if not root.handlers:
        root.addHandler(handler)

    _configured = True


def get_logger(name: str, level: str = "INFO") -> logging.Logger:
    """
    Create and return a named logger configured for structured logging.

    Args:
        name: Logger name (typically __name__).
        level: Logging level string (DEBUG, INFO, WARNING, ERROR).

    Returns:
        A configured logging.Logger instance.
    """
    _configure_root_logger(level)
    return logging.getLogger(name)


def log_structured(logger: logging.Logger, level: int, message: str, **kwargs: Any) -> None:
    """
    Log a message with structured key-value metadata.

    Example:
        log_structured(logger, logging.INFO, "API Request", endpoint="/api/v1/analyze", status_code=200, elapsed_ms=45.2)
    """
    logger.log(level, message, extra={"extra_fields": kwargs})

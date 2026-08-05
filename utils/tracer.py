"""
OpenTelemetry tracing and context propagation module.

Provides tracing initialization for Flask and Requests, and trace_id / span_id
extraction helpers for structured logging integration.
"""

from typing import Optional

from flask import Flask
from opentelemetry import trace
from opentelemetry.instrumentation.flask import FlaskInstrumentor
from opentelemetry.instrumentation.requests import RequestsInstrumentor
from opentelemetry.sdk.trace import TracerProvider
from opentelemetry.sdk.trace.export import BatchSpanProcessor, ConsoleSpanExporter

from config import Config
from utils.logger import get_logger, log_structured

logger = get_logger(__name__)
_tracer_initialized: bool = False


def init_tracer(app: Flask) -> None:
    """Initialize OpenTelemetry tracing instrumentation for Flask app and Requests."""
    global _tracer_initialized
    if _tracer_initialized or not Config.OPENTELEMETRY_ENABLED:
        return

    try:
        provider = TracerProvider()
        # Attach processor if running in non-testing mode
        if not Config.TESTING:
            processor = BatchSpanProcessor(ConsoleSpanExporter())
            provider.add_span_processor(processor)
        else:
            from opentelemetry.sdk.trace.export import SimpleSpanProcessor
            from opentelemetry.sdk.trace.export.in_memory_span_exporter import InMemorySpanExporter

            provider.add_span_processor(SimpleSpanProcessor(InMemorySpanExporter()))

        trace.set_tracer_provider(provider)

        FlaskInstrumentor().instrument_app(app, tracer_provider=provider)
        RequestsInstrumentor().instrument(tracer_provider=provider)

        _tracer_initialized = True
        log_structured(logger, 20, "OpenTelemetry tracing initialized")
    except Exception as e:
        log_structured(logger, 30, "OpenTelemetry tracing initialization skipped", error=str(e))


def get_current_trace_id() -> Optional[str]:
    """Retrieve active OpenTelemetry hex Trace ID string if available."""
    span = trace.get_current_span()
    if span and span.get_span_context().is_valid:
        return f"{span.get_span_context().trace_id:032x}"
    return None


def get_current_span_id() -> Optional[str]:
    """Retrieve active OpenTelemetry hex Span ID string if available."""
    span = trace.get_current_span()
    if span and span.get_span_context().is_valid:
        return f"{span.get_span_context().span_id:016x}"
    return None

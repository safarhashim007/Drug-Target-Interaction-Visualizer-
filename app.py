"""
Drug-Target Interaction Visualizer — Application Entry Point

Version 2.4.0
Flask application factory with security headers, CORS, rate limiting,
OpenAPI documentation (Swagger UI at /docs, spec at /openapi.json),
Prometheus metrics (GET /metrics), OpenTelemetry tracing, structured logging,
and environment-based configuration.
"""

import os
import time
from typing import Any, Optional, Type

from flasgger import Swagger  # type: ignore
from flask import Flask, Response, g, jsonify, render_template, request, send_from_directory
from flask_cors import CORS  # type: ignore
from flask_limiter import Limiter  # type: ignore
from flask_limiter.util import get_remote_address  # type: ignore

from api.security import protect_request
from config import BaseConfig, get_config, validate_auth_config
from services.passkey_service import PasskeyService
from utils.exceptions import AppBaseError
from utils.logger import get_logger, log_structured
from utils.metrics import HTTP_REQUEST_COUNT, HTTP_REQUEST_LATENCY, init_metrics
from utils.tracer import init_tracer
from workspace.project_manager import SQLiteProjectManager

logger = get_logger(__name__)

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
FRONTEND_DIST_DIR = os.path.join(BASE_DIR, "frontend", "dist")


def create_app(config_class: Optional[Type[BaseConfig]] = None) -> Flask:
    """
    Application factory — creates and configures the Flask application.

    Args:
        config_class: Configuration class (subclass of BaseConfig).
                      If None, resolves automatically via get_config().

    Returns:
        Configured Flask instance.
    """
    if config_class is None:
        config_class = get_config()

    validate_auth_config(config_class)

    if os.path.exists(FRONTEND_DIST_DIR):
        application = Flask(__name__, static_folder=None)
    else:
        application = Flask(__name__)

    application.config.from_object(config_class)
    application.config["MAX_CONTENT_LENGTH"] = config_class.MAX_PAYLOAD_SIZE
    application.config.update(
        SESSION_COOKIE_HTTPONLY=True,
        SESSION_COOKIE_SAMESITE="Lax",
        SESSION_COOKIE_SECURE=not config_class.DEBUG,
    )
    application.before_request(protect_request)
    application.extensions["project_manager"] = SQLiteProjectManager(
        config_class.PROJECT_DATABASE_PATH
    )

    application.extensions["passkey_service"] = PasskeyService(
        database_path=config_class.PASSKEY_DATABASE_PATH,
        rp_id=config_class.WEBAUTHN_RP_ID,
        rp_name=config_class.WEBAUTHN_RP_NAME,
        origins=config_class.WEBAUTHN_ORIGINS.split(","),
    )

    # ── Security & CORS ──────────────────────────────────────────────────
    CORS(
        application,
        resources={r"/api/*": {"origins": config_class.CORS_ALLOWED_ORIGINS.split(",")}},
    )

    # ── Rate Limiting ────────────────────────────────────────────────────
    limiter = Limiter(
        app=application,
        key_func=get_remote_address,
        default_limits=[config_class.RATE_LIMIT_DEFAULT],
        storage_uri="memory://",
    )

    # ── Prometheus Metrics & OpenTelemetry Tracing ──────────────────────
    if config_class.PROMETHEUS_ENABLED:
        init_metrics(application)

    if config_class.OPENTELEMETRY_ENABLED:
        init_tracer(application)

    # ── OpenAPI / Swagger Documentation ─────────────────────────────────
    swagger_template = {
        "swagger": "2.0",
        "info": {
            "title": "Drug-Target Interaction Visualizer API",
            "description": (
                "RESTful API for molecular structure analysis, descriptor calculation,"
                " target binding prediction, metrics, and profiling."
            ),
            "version": config_class.VERSION,
        },
        "basePath": "/",
    }
    swagger_config = {
        "headers": [],
        "specs": [
            {
                "endpoint": "openapi",
                "route": "/openapi.json",
                "rule_filter": lambda rule: True,
                "model_filter": lambda tag: True,
            }
        ],
        "static_url_path": "/flasgger_static",
        "swagger_ui": True,
        "specs_route": "/docs/",
    }
    Swagger(application, template=swagger_template, config=swagger_config)

    # ── Register API Blueprint ───────────────────────────────────────────
    from api.routes import api_bp, password_login

    application.register_blueprint(api_bp, url_prefix="/api/v1")
    application.register_blueprint(api_bp, url_prefix="/api", name="api_compat")

    def limited_password_login() -> Any:
        return password_login()

    # Flask-Limiter wraps a weak reference; retain this factory-local view.
    application.extensions["login_view"] = limited_password_login
    application.extensions["login_limiter"] = limiter
    for prefix in ("api", "api_compat"):
        endpoint = prefix + ".password_login"
        application.view_functions[endpoint] = limiter.shared_limit(
            "5 per minute", scope="password-login"
        )(limited_password_login)

    # ── Index & Single Page Application (SPA) Routing ────────────────────
    @application.route("/", defaults={"path": ""})
    @application.route("/<path:path>")
    def index_or_spa(path: str = "") -> Any:
        if path and (
            path.startswith("api")
            or path.startswith("metrics")
            or path.startswith("docs")
            or (path == "openapi.json")
        ):
            return jsonify({"error": "Resource not found"}), 404

        if os.path.exists(FRONTEND_DIST_DIR):
            file_path = os.path.join(FRONTEND_DIST_DIR, path)
            if path and os.path.exists(file_path) and os.path.isfile(file_path):
                return send_from_directory(FRONTEND_DIST_DIR, path)
            return send_from_directory(FRONTEND_DIST_DIR, "index.html")

        return render_template("index.html")

    # ── Request Timing & Structured Logging Middleware ───────────────────
    @application.before_request
    def before_request_hook() -> None:
        g.start_time = time.time()

    @application.after_request
    def after_request_hook(response: Response) -> Response:
        if request.path.startswith("/api"):
            response.headers["Cache-Control"] = "no-store"
        # Add Anti-Theft & Strict Security Headers
        response.headers["X-Content-Type-Options"] = "nosniff"
        response.headers["X-Frame-Options"] = "DENY"
        response.headers["X-XSS-Protection"] = "1; mode=block"
        response.headers["Referrer-Policy"] = "strict-origin-when-cross-origin"
        response.headers["Permissions-Policy"] = "camera=(), microphone=(), geolocation=()"
        response.headers["X-Molevia-Copyright"] = (
            "Proprietary Intellectual Property - Molevia AI. Unauthorized reproduction or scraping is prohibited."
        )

        # Log structured request metadata and record Prometheus metrics for API calls
        if request.path.startswith("/api"):
            elapsed_sec = time.time() - getattr(g, "start_time", time.time())
            elapsed_ms = round(elapsed_sec * 1000, 2)

            HTTP_REQUEST_COUNT.labels(
                method=request.method,
                endpoint=request.path,
                status_code=response.status_code,
            ).inc()
            HTTP_REQUEST_LATENCY.labels(endpoint=request.path).observe(elapsed_sec)

            log_structured(
                logger,
                10 if response.status_code < 400 else 30,
                "HTTP Request",
                method=request.method,
                path=request.path,
                status_code=response.status_code,
                elapsed_ms=elapsed_ms,
            )
        return response

    # ── Centralized Error Handling ───────────────────────────────────────
    @application.errorhandler(AppBaseError)
    def handle_app_error(error: AppBaseError) -> Any:
        """Handle custom application exceptions with JSON responses."""
        log_structured(
            logger,
            30,
            "Application Error",
            status_code=error.status_code,
            error_message=error.message,
        )
        return jsonify({"error": error.message}), error.status_code

    @application.errorhandler(500)
    def handle_internal_error(error: Any) -> Any:
        """Catch-all for unhandled 500 exceptions."""
        log_structured(logger, 40, "Unhandled Internal Error", error=str(error))
        return jsonify({"error": "Internal server error"}), 500

    log_structured(
        logger,
        20,
        "Application initialized",
        version=config_class.VERSION,
        environment=config_class.__name__,
    )
    return application


# Global application object for Gunicorn WSGI servers
app = create_app()


if __name__ == "__main__":
    current_config = get_config()
    app.run(
        debug=current_config.DEBUG,
        host=current_config.HOST,
        port=current_config.PORT,
    )

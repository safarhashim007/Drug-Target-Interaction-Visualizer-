"""Session and CSRF policy shared by both API prefixes."""

import secrets
from typing import Optional

from flask import Response, current_app, jsonify, request, session

PUBLIC_ENDPOINTS = {
    "health_check",
    "version_info",
    "password_login",
    "session_status",
    "passkey_authentication_options",
    "passkey_authentication_verify",
}


def csrf_token() -> str:
    if "csrf_token" not in session:
        session["csrf_token"] = secrets.token_urlsafe(32)
    return str(session["csrf_token"])


def authenticated() -> bool:
    return bool(session.get("auth_user") == current_app.config["AUTH_DEMO_USERNAME"])


def protect_request() -> Optional[tuple[Response, int]]:
    """Require a server session for data and a CSRF token for mutations."""
    api_request = request.blueprint in {"api", "api_compat"}
    if not api_request:
        if request.path.startswith(("/metrics", "/docs", "/openapi.json")) and not authenticated():
            return jsonify({"error": "Sign in to access this resource."}), 401
        return None

    endpoint = (request.endpoint or "").rsplit(".", 1)[-1]
    if "passkey" in endpoint and not current_app.config["PASSKEYS_ENABLED"]:
        return jsonify({"error": "Passkeys are disabled for this disposable demo."}), 404
    if endpoint not in PUBLIC_ENDPOINTS and not authenticated():
        return jsonify({"error": "Your session has expired. Please sign in."}), 401
    if request.method not in {"GET", "HEAD", "OPTIONS"}:
        expected = session.get("csrf_token", "")
        supplied = request.headers.get("X-CSRF-Token", "")
        if not expected or not secrets.compare_digest(expected, supplied):
            return jsonify({"error": "CSRF token missing or invalid. Refresh and retry."}), 403
        origin = request.headers.get("Origin")
        allowed = current_app.config["CORS_ALLOWED_ORIGINS"].split(",")
        if origin and origin.rstrip("/") not in [item.strip().rstrip("/") for item in allowed]:
            return jsonify({"error": "Request origin is not allowed."}), 403
    return None

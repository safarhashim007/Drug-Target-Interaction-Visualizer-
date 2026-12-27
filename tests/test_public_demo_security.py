"""Real session/CSRF boundaries and restart-consistent disposable storage."""

import pytest
from flask.testing import FlaskClient

from api.security import PUBLIC_ENDPOINTS
from app import create_app
from config import TestingConfig, validate_auth_config
from workspace.project_manager import SQLiteProjectManager


def raw_client(application):
    return FlaskClient(application, application.response_class)


def login(client, application, prefix="/api/v1"):
    token = client.get(prefix + "/auth/session").get_json()["csrf_token"]
    response = client.post(
        prefix + "/auth/login",
        json={
            "username": application.config["AUTH_DEMO_USERNAME"],
            "password": application.config["AUTH_DEMO_PASSWORD"],
        },
        headers={"X-CSRF-Token": token},
    )
    assert response.status_code == 200
    return response.get_json()["csrf_token"]


def test_every_non_public_api_route_requires_a_session(app):
    client = raw_client(app)
    for rule in app.url_map.iter_rules():
        if (
            rule.endpoint.startswith(("api.", "api_compat."))
            and rule.endpoint.rsplit(".", 1)[-1] not in PUBLIC_ENDPOINTS
        ):
            path = (
                str(rule)
                .replace("<project_id>", "example")
                .replace("<workflow_id>", "example")
                .replace("<path:drug>", "aspirin")
                .replace("<path:disease>", "example")
                .replace("<path:compound>", "CCO")
            )
            method = next(m for m in ("GET", "POST", "DELETE", "PUT", "PATCH") if m in rule.methods)
            assert client.open(path, method=method).status_code == 401, (path, method)
    assert client.get("/api/v1/health").status_code == 200
    assert client.get("/api/version").status_code == 200
    for path in ("/metrics", "/docs/", "/openapi.json"):
        assert client.get(path).status_code == 401


@pytest.mark.parametrize("prefix", ["/api/v1", "/api"])
def test_mutations_need_csrf_and_allowed_origin(app, prefix):
    client = raw_client(app)
    credentials = {
        "username": app.config["AUTH_DEMO_USERNAME"],
        "password": app.config["AUTH_DEMO_PASSWORD"],
    }
    assert client.post(prefix + "/auth/login", json=credentials).status_code == 403
    token = login(client, app, prefix)
    assert client.post(prefix + "/projects", json={"name": "denied"}).status_code == 403
    assert (
        client.post(
            prefix + "/projects", json={"name": "denied"}, headers={"X-CSRF-Token": "wrong"}
        ).status_code
        == 403
    )
    assert (
        client.post(
            prefix + "/projects",
            json={"name": "denied"},
            headers={"X-CSRF-Token": token, "Origin": "https://other.invalid"},
        ).status_code
        == 403
    )
    assert client.get(prefix + "/projects").get_json()["total"] == 0
    response = client.post(
        prefix + "/projects",
        json={"name": "public molecule"},
        headers={"X-CSRF-Token": token, "Origin": "http://localhost:3000"},
    )
    assert response.status_code == 201
    assert client.get(prefix + "/projects/" + response.get_json()["id"]).status_code == 200
    assert client.post(prefix + "/auth/logout", headers={"X-CSRF-Token": token}).status_code == 200
    assert client.get(prefix + "/projects").status_code == 401
    state = client.get(prefix + "/auth/session")
    assert not state.get_json()["authenticated"]
    assert state.headers["Cache-Control"] == "no-store"


def test_demo_cannot_enroll_passkeys(tmp_path):
    config = type(
        "DemoConfig",
        (TestingConfig,),
        {
            "DEMO_MODE": True,
            "PASSKEYS_ENABLED": False,
            "PROJECT_DATABASE_PATH": str(tmp_path / "projects.db"),
            "PASSKEY_DATABASE_PATH": str(tmp_path / "keys.db"),
        },
    )
    application = create_app(config)
    client = raw_client(application)
    state = client.get("/api/v1/auth/session").get_json()
    assert state["demo_mode"] and not state["passkeys_enabled"]
    assert client.post("/api/v1/auth/passkeys/registration/options").status_code == 404


@pytest.mark.parametrize(
    "origin,cors",
    [
        ("http://demo.invalid", "https://demo.invalid"),
        ("https://user:password@demo.invalid", "https://demo.invalid"),
        ("https://demo.invalid/path", "https://demo.invalid"),
        ("https://demo.invalid", "*"),
    ],
)
def test_production_requires_explicit_https_origin(origin, cors):
    config = type(
        "BadProductionConfig",
        (TestingConfig,),
        {"DEBUG": False, "PUBLIC_BASE_URL": origin, "CORS_ALLOWED_ORIGINS": cors},
    )
    with pytest.raises(RuntimeError, match="origin"):
        validate_auth_config(config)


def test_login_rate_limit_is_shared_by_aliases(tmp_path):
    config = type(
        "RateLimitConfig",
        (TestingConfig,),
        {
            "RATELIMIT_ENABLED": True,
            "PROJECT_DATABASE_PATH": str(tmp_path / "projects.db"),
            "PASSKEY_DATABASE_PATH": str(tmp_path / "keys.db"),
        },
    )
    application = create_app(config)
    client = raw_client(application)
    token = client.get("/api/v1/auth/session").get_json()["csrf_token"]
    for i in range(5):
        prefix = "/api" if i % 2 else "/api/v1"
        assert (
            client.post(
                prefix + "/auth/login", json={}, headers={"X-CSRF-Token": token}
            ).status_code
            == 401
        )
    assert (
        client.post("/api/auth/login", json={}, headers={"X-CSRF-Token": token}).status_code == 429
    )


def test_projects_survive_store_recreation_and_are_isolated(tmp_path):
    path = str(tmp_path / "projects.db")
    first = SQLiteProjectManager(path)
    project = first.create_project("Aspirin", "COX2 context", ["demo"])
    second = SQLiteProjectManager(path)
    assert second.get_project(project.id).to_dict() == project.to_dict()
    assert second.list_projects()[0].name == "Aspirin"
    assert second.get_project("missing") is None
    assert SQLiteProjectManager(str(tmp_path / "other.db")).list_projects() == []


@pytest.mark.parametrize(
    "payload",
    [{"name": ""}, {"name": 1}, {"name": "demo", "tags": "bad"}, {"name": "demo", "tags": [1]}],
)
def test_project_validation(client, payload):
    assert client.post("/api/v1/projects", json=payload).status_code == 400

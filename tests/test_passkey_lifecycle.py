"""Exercise passkey persistence and routes with an isolated SQLite store.

Cryptographic verification is replaced only at the library boundary. These are
application-flow tests, not proof of biometric or WebAuthn cryptographic security.
"""

import sqlite3
from contextlib import closing
from types import SimpleNamespace

import pytest

from app import create_app
from config import TestingConfig
from services import passkey_service
from services.passkey_service import PasskeyError, PasskeyService


@pytest.fixture
def isolated_app(tmp_path):
    config = type(
        "IsolatedPasskeyConfig",
        (TestingConfig,),
        {
            "PASSKEY_DATABASE_PATH": str(tmp_path / "passkeys.sqlite3"),
            "WEBAUTHN_ORIGINS": "http://localhost",
        },
    )
    return create_app(config)


@pytest.fixture
def authenticated_client(isolated_app):
    client = isolated_app.test_client()
    response = client.post(
        "/api/v1/auth/login",
        json={
            "username": isolated_app.config["AUTH_DEMO_USERNAME"],
            "password": isolated_app.config["AUTH_DEMO_PASSWORD"],
        },
    )
    assert response.status_code == 200
    return client


def test_unauthenticated_passkey_management_and_expired_challenge(isolated_app):
    client = isolated_app.test_client()
    assert client.get("/api/v1/auth/passkeys/status").status_code == 401
    assert client.post("/api/v1/auth/passkeys/delete").status_code == 401
    assert client.post("/api/v1/auth/passkeys/registration/options").status_code == 401
    response = client.post("/api/v1/auth/passkeys/authentication/verify", json={})
    assert response.status_code == 401
    assert "expired" in response.get_json()["error"].lower()


def test_passkey_registration_authentication_and_revocation(
    isolated_app, authenticated_client, monkeypatch
):
    client = authenticated_client
    assert client.get("/api/v1/auth/passkeys/status").get_json()["enrolled"] is False
    options = client.post("/api/v1/auth/passkeys/registration/options")
    assert options.status_code == 200
    assert options.get_json()["challenge"]
    expected = passkey_service.base64url_to_bytes(options.get_json()["challenge"])
    user = isolated_app.config["AUTH_DEMO_USERNAME"]
    raw_id = b"test-credential"
    public_key = b"test-public-key"

    def verify_registration(**kwargs):
        assert kwargs["expected_challenge"] == expected
        assert kwargs["expected_rp_id"] == "localhost"
        assert kwargs["expected_origin"] == "http://localhost"
        assert kwargs["require_user_verification"] is True
        return SimpleNamespace(credential_id=raw_id, credential_public_key=public_key, sign_count=1)

    monkeypatch.setattr(passkey_service, "verify_registration_response", verify_registration)
    payload = {"credential": {"id": "fixture"}, "person_name": "Test researcher"}
    enrolled = client.post("/api/v1/auth/passkeys/registration/verify", json=payload)
    assert enrolled.status_code == 200
    assert enrolled.get_json()["person_name"] == "Test researcher"
    status = client.get("/api/v1/auth/passkeys/status").get_json()
    assert status["enrolled"] is True
    assert status["user_name"] == user
    assert status["max_capacity"] == 1
    assert client.post("/api/v1/auth/passkeys/registration/verify", json=payload).status_code == 400

    assert client.post("/api/v1/auth/logout").get_json()["authenticated"] is False
    assert client.get("/api/v1/auth/passkeys/status").status_code == 401
    options = client.post("/api/v1/auth/passkeys/authentication/options")
    assert options.status_code == 200
    challenge = passkey_service.base64url_to_bytes(options.get_json()["challenge"])

    def verify_authentication(**kwargs):
        assert kwargs["expected_challenge"] == challenge
        assert kwargs["credential_public_key"] == public_key
        assert kwargs["credential_current_sign_count"] == 1
        assert kwargs["require_user_verification"] is True
        return SimpleNamespace(new_sign_count=2)

    monkeypatch.setattr(passkey_service, "verify_authentication_response", verify_authentication)
    assertion = {"rawId": passkey_service.bytes_to_base64url(raw_id)}
    response = client.post("/api/v1/auth/passkeys/authentication/verify", json=assertion)
    assert response.status_code == 200
    assert response.get_json()["user"] == user
    service = isolated_app.extensions["passkey_service"]
    stored = service._credential_by_id(raw_id)
    assert stored.sign_count == 2
    assert stored.last_used_at is not None
    assert service.has_passkey(user)
    assert (
        client.post("/api/v1/auth/passkeys/authentication/verify", json=assertion).status_code
        == 401
    )

    assert client.post("/api/v1/auth/passkeys/delete").get_json()["success"] is True
    assert client.get("/api/v1/auth/passkeys/status").get_json()["enrolled"] is False
    assert not service.has_passkey(user)
    assert client.post("/api/v1/auth/passkeys/authentication/options").status_code == 200
    assert (
        client.post("/api/v1/auth/passkeys/authentication/verify", json=assertion).status_code
        == 401
    )


@pytest.mark.parametrize(
    "origin",
    [
        "https://unrelated.invalid",
        "https://other.onrender.com",
        "https://other.vercel.app",
        "https://other.molevia.ai",
    ],
)
def test_origin_rejected_before_registration_verification(tmp_path, origin):
    service = PasskeyService(str(tmp_path / "keys.db"), "localhost", "Test", ["http://localhost"])
    with pytest.raises(PasskeyError, match="not authorized"):
        service.verify_registration("user", {}, b"challenge", origin)


def test_passkey_rp_uses_configuration_not_forwarded_host(authenticated_client):
    response = authenticated_client.post(
        "/api/v1/auth/passkeys/registration/options",
        headers={"X-Forwarded-Host": "other.onrender.com"},
    )
    assert response.status_code == 200
    assert response.get_json()["rp"]["id"] == "localhost"


def test_legacy_passkey_schema_migration(tmp_path):
    path = tmp_path / "legacy.db"
    with closing(sqlite3.connect(path)) as db, db:
        db.execute("""CREATE TABLE passkeys (
                credential_id BLOB PRIMARY KEY, user_name TEXT NOT NULL,
                public_key BLOB NOT NULL, sign_count INTEGER NOT NULL,
                created_at TEXT NOT NULL, last_used_at TEXT
            )""")
        db.execute(
            "INSERT INTO passkeys VALUES (?, ?, ?, ?, ?, ?)",
            (b"old-id", "old-user", b"old-key", 1, "2026-01-01", None),
        )
    service = PasskeyService(str(path), "localhost", "Test", ["http://localhost"])
    assert service.get_master_status()["enrolled"] is True
    assert service._credential_by_id(b"old-id").person_name == "Primary Researcher (Master Key)"


def test_sqlite_transaction_closes_and_rolls_back(tmp_path):
    service = PasskeyService(str(tmp_path / "keys.db"), "localhost", "Test", [])
    with service._connection() as connection:
        connection.execute(
            "INSERT INTO passkeys (credential_id, user_name, public_key) VALUES (?, ?, ?)",
            (b"first", "researcher", b"public"),
        )
    with pytest.raises(sqlite3.ProgrammingError, match="closed"):
        connection.execute("SELECT 1")
    assert service.has_passkey("researcher")

    with pytest.raises(RuntimeError, match="abort"):
        with service._connection() as failed:
            failed.execute("DELETE FROM passkeys")
            raise RuntimeError("abort")
    with pytest.raises(sqlite3.ProgrammingError, match="closed"):
        failed.execute("SELECT 1")
    assert service.has_passkey("researcher")

"""Fail-closed authentication configuration and session checks."""

import pytest

from app import create_app
from config import TestingConfig


@pytest.mark.parametrize("setting", ["SECRET_KEY", "AUTH_DEMO_USERNAME", "AUTH_DEMO_PASSWORD"])
def test_startup_rejects_missing_auth_setting(setting):
    invalid = type("MissingAuthConfig", (TestingConfig,), {setting: ""})
    with pytest.raises(RuntimeError, match=setting):
        create_app(invalid)


def test_startup_rejects_short_secret():
    invalid = type("WeakSecretConfig", (TestingConfig,), {"SECRET_KEY": "short"})
    with pytest.raises(RuntimeError, match="SECRET_KEY"):
        create_app(invalid)


def test_startup_rejects_reused_username():
    invalid = type(
        "WeakLoginConfig",
        (TestingConfig,),
        {"AUTH_DEMO_PASSWORD": TestingConfig.AUTH_DEMO_USERNAME},
    )
    with pytest.raises(RuntimeError, match="AUTH_DEMO_PASSWORD"):
        create_app(invalid)


def test_valid_config_accepts_login_and_rejects_bad_password(client):
    username = TestingConfig.AUTH_DEMO_USERNAME
    rejected = client.post(
        "/api/v1/auth/login", json={"username": username, "password": "incorrect"}
    )
    assert rejected.status_code == 401
    accepted = client.post(
        "/api/v1/auth/login",
        json={"username": username, "password": TestingConfig.AUTH_DEMO_PASSWORD},
    )
    assert accepted.status_code == 200
    assert accepted.get_json()["authenticated"] is True

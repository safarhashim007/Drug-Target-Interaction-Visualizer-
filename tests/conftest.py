"""
Pytest fixtures shared across all test modules.
"""

import os
import secrets
from typing import Generator

import pytest
from flask import Flask
from flask.testing import FlaskClient

from tests.helpers import CsrfClient, authenticated_test_client

Flask.test_client_class = CsrfClient

# Test-only, ephemeral values before importing the module-level WSGI app.
os.environ["SECRET_KEY"] = secrets.token_hex(32)
os.environ["AUTH_DEMO_USERNAME"] = "pytest-" + secrets.token_hex(8)
os.environ["AUTH_DEMO_PASSWORD"] = secrets.token_urlsafe(32)

from app import create_app  # noqa: E402 -- configure ephemeral test credentials before import
from config import TestingConfig  # noqa: E402


@pytest.fixture
def app(tmp_path) -> Generator[Flask, None, None]:
    """Create a Flask application instance configured for testing."""
    config = type(
        "IsolatedTestConfig",
        (TestingConfig,),
        {
            "PROJECT_DATABASE_PATH": str(tmp_path / "projects.sqlite3"),
            "PASSKEY_DATABASE_PATH": str(tmp_path / "passkeys.sqlite3"),
        },
    )
    application = create_app(config)
    yield application


@pytest.fixture
def client(app: Flask) -> FlaskClient:
    """Create a Flask test client."""
    return authenticated_test_client(app)

"""
Pytest fixtures shared across all test modules.
"""

import os
import secrets
from typing import Generator

import pytest
from flask import Flask
from flask.testing import FlaskClient

# Test-only, ephemeral values before importing the module-level WSGI app.
os.environ["SECRET_KEY"] = secrets.token_hex(32)
os.environ["AUTH_DEMO_USERNAME"] = "pytest-" + secrets.token_hex(8)
os.environ["AUTH_DEMO_PASSWORD"] = secrets.token_urlsafe(32)

from app import create_app
from config import TestingConfig


@pytest.fixture
def app() -> Generator[Flask, None, None]:
    """Create a Flask application instance configured for testing."""
    application = create_app(TestingConfig)
    yield application


@pytest.fixture
def client(app: Flask) -> FlaskClient:
    """Create a Flask test client."""
    return app.test_client()

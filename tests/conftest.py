"""
Pytest fixtures shared across all test modules.
"""

from typing import Generator

import pytest
from flask import Flask
from flask.testing import FlaskClient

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

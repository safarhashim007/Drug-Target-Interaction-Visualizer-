"""
Centralized configuration management for the Drug-Target Interaction Visualizer.

Provides environment-based configuration classes (DevelopmentConfig,
TestingConfig, ProductionConfig) with explicit type hints and default values.
"""

import os
from typing import Final, Type
from urllib.parse import urlparse


class BaseConfig:
    """Base application configuration containing shared settings."""

    # ── Application Info ────────────────────────────────────────────────
    VERSION: Final[str] = "1.0.0"

    API_PREFIX: Final[str] = "v1"

    # ── Flask ────────────────────────────────────────────────────────────
    DEBUG: bool = os.environ.get("DEBUG", "false").lower() in ("true", "1", "yes")
    TESTING: bool = False
    HOST: str = os.environ.get("HOST", "0.0.0.0")
    PORT: int = int(os.environ.get("PORT", 5001))
    SECRET_KEY: str = os.environ.get("SECRET_KEY", "")
    MAX_PAYLOAD_SIZE: int = int(os.environ.get("MAX_PAYLOAD_SIZE", 2 * 1024 * 1024))  # 2MB

    # ── Authentication / WebAuthn ────────────────────────────────────────
    # Authentication secrets must be provisioned explicitly in every environment.
    AUTH_DEMO_USERNAME: str = os.environ.get("AUTH_DEMO_USERNAME", "")
    AUTH_DEMO_PASSWORD: str = os.environ.get("AUTH_DEMO_PASSWORD", "")
    PUBLIC_BASE_URL: str = os.environ.get("PUBLIC_BASE_URL") or os.environ.get(
        "RENDER_EXTERNAL_URL", ""
    )
    DEMO_MODE: bool = os.environ.get("DEMO_MODE", "true" if os.environ.get("APP_ENV") == "production" else "false").lower() == "true"
    PASSKEYS_ENABLED: bool = (
        os.environ.get("PASSKEYS_ENABLED", "false" if DEMO_MODE else "true").lower() == "true"
    )
    PROJECT_DATABASE_PATH: str = os.environ.get(
        "PROJECT_DATABASE_PATH",
        os.path.join(os.path.dirname(__file__), "instance", "projects.sqlite3"),
    )
    WEBAUTHN_RP_ID: str = os.environ.get(
        "WEBAUTHN_RP_ID", urlparse(PUBLIC_BASE_URL).hostname or "localhost"
    )
    WEBAUTHN_RP_NAME: str = os.environ.get("WEBAUTHN_RP_NAME", "Molevia AI")
    WEBAUTHN_ORIGINS: str = os.environ.get(
        "WEBAUTHN_ORIGINS", "http://localhost:3000,http://127.0.0.1:3000,http://localhost:5001"
    )
    PASSKEY_DATABASE_PATH: str = os.environ.get(
        "PASSKEY_DATABASE_PATH",
        os.path.join(os.path.dirname(__file__), "instance", "passkeys.sqlite3"),
    )

    # ── PubChem API ──────────────────────────────────────────────────────
    PUBCHEM_BASE_URL: str = os.environ.get(
        "PUBCHEM_BASE_URL",
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound",
    )
    PUBCHEM_TIMEOUT: int = int(os.environ.get("PUBCHEM_TIMEOUT", 10))
    PUBCHEM_NAME_TIMEOUT: int = int(os.environ.get("PUBCHEM_NAME_TIMEOUT", 2))
    PUBCHEM_SDF_TIMEOUT: int = int(os.environ.get("PUBCHEM_SDF_TIMEOUT", 15))
    PUBCHEM_CACHE_TTL: int = int(os.environ.get("PUBCHEM_CACHE_TTL", 300))

    # ── Redis Caching & Cache Fallback ───────────────────────────────────
    REDIS_URL: str = os.environ.get("REDIS_URL", "redis://localhost:6379/0")
    REDIS_ENABLED: bool = os.environ.get("REDIS_ENABLED", "true").lower() in ("true", "1", "yes")
    REDIS_SOCKET_TIMEOUT: float = float(os.environ.get("REDIS_SOCKET_TIMEOUT", 1.5))

    # ── Observability & Monitoring ───────────────────────────────────────
    PROMETHEUS_ENABLED: bool = os.environ.get("PROMETHEUS_ENABLED", "true").lower() in (
        "true",
        "1",
        "yes",
    )
    OPENTELEMETRY_ENABLED: bool = os.environ.get("OPENTELEMETRY_ENABLED", "true").lower() in (
        "true",
        "1",
        "yes",
    )

    # ── HTTP Reliability & Connection Pooling ─────────────────────────────
    USER_AGENT: str = os.environ.get("USER_AGENT", "DrugTargetVisualizer/2.4")
    SSL_VERIFY: bool = os.environ.get("SSL_VERIFY", "true").lower() in ("true", "1", "yes")
    HTTP_POOL_CONNECTIONS: int = int(os.environ.get("HTTP_POOL_CONNECTIONS", 10))
    HTTP_POOL_MAXSIZE: int = int(os.environ.get("HTTP_POOL_MAXSIZE", 20))
    HTTP_MAX_RETRIES: int = int(os.environ.get("HTTP_MAX_RETRIES", 3))
    HTTP_BACKOFF_FACTOR: float = float(os.environ.get("HTTP_BACKOFF_FACTOR", 0.5))

    # ── Security & CORS & Rate Limiting ───────────────────────────────────
    CORS_ALLOWED_ORIGINS: str = os.environ.get(
        "CORS_ALLOWED_ORIGINS",
        PUBLIC_BASE_URL
        or PUBLIC_BASE_URL
        or "http://localhost:3000,http://127.0.0.1:3000,http://localhost:5001",
    )
    RATE_LIMIT_DEFAULT: str = os.environ.get("RATE_LIMIT_DEFAULT", "10000 per minute")

    # ── Input Validation ─────────────────────────────────────────────────
    MAX_QUERY_LENGTH: int = int(os.environ.get("MAX_QUERY_LENGTH", 500))
    MAX_SMILES_LENGTH: int = int(os.environ.get("MAX_SMILES_LENGTH", 2000))
    MAX_CID_LENGTH: int = int(os.environ.get("MAX_CID_LENGTH", 20))

    # ── Visualization ────────────────────────────────────────────────────
    SVG_WIDTH: int = int(os.environ.get("SVG_WIDTH", 450))
    SVG_HEIGHT: int = int(os.environ.get("SVG_HEIGHT", 280))
    EMBED_RANDOM_SEED: int = int(os.environ.get("EMBED_RANDOM_SEED", 42))

    # ── Logging ──────────────────────────────────────────────────────────
    LOG_LEVEL: str = os.environ.get("LOG_LEVEL", "INFO")


class DevelopmentConfig(BaseConfig):
    """Development environment configuration."""

    DEBUG: bool = True
    LOG_LEVEL: str = os.environ.get("LOG_LEVEL", "DEBUG")


class TestingConfig(BaseConfig):
    """Testing environment configuration."""

    TESTING: bool = True
    DEBUG: bool = True
    SSL_VERIFY: bool = False
    REDIS_ENABLED: bool = False
    LOG_LEVEL: str = "WARNING"
    RATELIMIT_ENABLED: bool = False


class ProductionConfig(BaseConfig):
    """Production environment configuration."""

    DEBUG: bool = False
    LOG_LEVEL: str = os.environ.get("LOG_LEVEL", "INFO")


CONFIG_MAP: Final[dict[str, Type[BaseConfig]]] = {
    "development": DevelopmentConfig,
    "testing": TestingConfig,
    "production": ProductionConfig,
}


def get_config(env_name: str | None = None) -> Type[BaseConfig]:
    """
    Retrieve configuration class based on environment name.

    Args:
        env_name: Environment identifier ('development', 'testing', 'production').
                  Defaults to APP_ENV or FLASK_ENV environment variables, or 'development'.

    Returns:
        Configuration class subclassing BaseConfig.
    """
    if not env_name:
        env_name = os.environ.get("APP_ENV") or os.environ.get("FLASK_ENV") or "development"
    env_clean = env_name.lower().strip()
    return CONFIG_MAP.get(env_clean, DevelopmentConfig)


def validate_auth_config(config_class: Type[BaseConfig]) -> None:
    """Fail closed before serving requests; never include secret values in errors."""
    username = config_class.AUTH_DEMO_USERNAME
    password = config_class.AUTH_DEMO_PASSWORD
    secret_key = config_class.SECRET_KEY
    missing = [
        name
        for name, value in (
            ("AUTH_DEMO_USERNAME", username),
            ("AUTH_DEMO_PASSWORD", password),
            ("SECRET_KEY", secret_key),
        )
        if not value or not value.strip()
    ]
    if missing:
        raise RuntimeError("Missing required authentication settings: " + ", ".join(missing))
    if len(secret_key) < 32 or secret_key.startswith(("your-secure-", "dev-secret-")):
        raise RuntimeError("SECRET_KEY must be a fresh random value of at least 32 characters")
    if len(password) < 12 or password.casefold() == username.casefold():
        raise RuntimeError(
            "AUTH_DEMO_PASSWORD must be at least 12 characters and differ from username"
        )
    if not config_class.DEBUG:
        url = urlparse(config_class.PUBLIC_BASE_URL)
        if (
            url.scheme != "https"
            or not url.hostname
            or url.username
            or url.password
            or url.path not in {"", "/"}
            or url.query
            or url.fragment
        ):
            raise RuntimeError("PUBLIC_BASE_URL must be the public HTTPS origin")
        origins = [origin.strip() for origin in config_class.CORS_ALLOWED_ORIGINS.split(",")]
        if not origins or any(
            not origin or "*" in origin or urlparse(origin).scheme != "https" for origin in origins
        ):
            raise RuntimeError("Production CORS origins must be explicit HTTPS origins")


# Default active Config reference for backward compatibility
Config = get_config()

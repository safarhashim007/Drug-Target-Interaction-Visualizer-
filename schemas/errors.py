"""
Error response schema.

Standardizes all JSON error responses returned by the API.
"""

from dataclasses import dataclass
from typing import Any, Dict


@dataclass
class ErrorResponse:
    """Schema for all API error responses."""

    error: str
    status_code: int = 400

    def to_dict(self) -> Dict[str, Any]:
        """Return dict without status_code (it goes in the HTTP status, not body)."""
        return {"error": self.error}

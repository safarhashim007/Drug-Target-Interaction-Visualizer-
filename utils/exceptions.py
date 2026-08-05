"""
Custom exception classes for the Drug-Target Interaction Visualizer.

Each exception maps to a specific failure domain, enabling precise error
handling in routes and clear JSON error responses to the client.
"""


class AppBaseError(Exception):
    """Base exception for all application-specific errors."""

    def __init__(self, message: str, status_code: int = 500) -> None:
        super().__init__(message)
        self.message: str = message
        self.status_code: int = status_code


class ValidationError(AppBaseError):
    """Raised when user input fails validation checks."""

    def __init__(self, message: str = "Invalid input") -> None:
        super().__init__(message, status_code=400)


class InvalidSmilesError(AppBaseError):
    """Raised when a SMILES string cannot be parsed by RDKit."""

    def __init__(self, smiles: str = "") -> None:
        detail = f": '{smiles}'" if smiles else ""
        super().__init__(f"Invalid SMILES string{detail}", status_code=400)


class InvalidCompoundError(AppBaseError):
    """Raised when a compound query cannot be resolved."""

    def __init__(self, query: str = "") -> None:
        detail = f' "{query}"' if query else ""
        super().__init__(f"Compound{detail} not found", status_code=404)


class PubChemUnavailableError(AppBaseError):
    """Raised when the PubChem PUG REST API is unreachable or returns an error."""

    def __init__(self, message: str = "PubChem service unavailable") -> None:
        super().__init__(message, status_code=502)


class RDKitCalculationError(AppBaseError):
    """Raised when an RDKit descriptor or property calculation fails."""

    def __init__(self, message: str = "Molecular property calculation failed") -> None:
        super().__init__(message, status_code=500)


class VisualizationError(AppBaseError):
    """Raised when 2D SVG or 3D MolBlock generation fails."""

    def __init__(self, message: str = "Visualization generation failed") -> None:
        super().__init__(message, status_code=500)

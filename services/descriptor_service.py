"""
Molecular descriptor calculation service.

Wraps RDKit descriptor calculations into a typed service function that
computes all physicochemical properties needed by the application.
"""

from typing import Any, TypedDict

from rdkit import Chem  # type: ignore
from rdkit.Chem import (
    QED,  # type: ignore
    Descriptors,  # type: ignore
)
from rdkit.Chem.GraphDescriptors import BertzCT  # type: ignore
from rdkit.Chem.rdMolDescriptors import (  # type: ignore
    CalcFractionCSP3,
    CalcNumAromaticRings,
    CalcNumRings,
    CalcMolFormula,
)

from utils.exceptions import InvalidSmilesError, RDKitCalculationError
from utils.logger import get_logger, log_structured
from utils.profiler import profile_function

logger = get_logger(__name__)


class MolecularDescriptorsDict(TypedDict):
    """Typed dictionary representing calculated molecular properties."""

    mw: float
    logp: float
    hbd: int
    hba: int
    tpsa: float
    rot_bonds: int
    qed: float
    rings: int
    aromatic_rings: int
    fsp3: float
    complexity: float
    formula: str


def parse_smiles(smiles: str) -> Any:
    """
    Parse a SMILES string into an RDKit Mol object.

    Args:
        smiles: SMILES representation of a molecule.

    Returns:
        RDKit Mol object.

    Raises:
        InvalidSmilesError: If the SMILES string cannot be parsed.
    """
    if not smiles:
        log_structured(logger, 30, "Empty SMILES provided", smiles=smiles)
        raise InvalidSmilesError(smiles)

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        log_structured(logger, 30, "Invalid SMILES parse failure", smiles=smiles[:80])
        raise InvalidSmilesError(smiles)
    return mol


@profile_function(operation="calculate_descriptors")
def calculate_descriptors(mol: Any) -> MolecularDescriptorsDict:
    """
    Compute all molecular descriptors from an RDKit Mol object.

    Calculates: MW, LogP, HBD, HBA, TPSA, Rotatable Bonds, QED,
    Ring Count, Aromatic Rings, Fraction sp3 Carbons, Bertz Complexity, Formula.

    Args:
        mol: RDKit Mol object.

    Returns:
        MolecularDescriptorsDict containing calculated values.

    Raises:
        RDKitCalculationError: If any descriptor calculation fails.
    """
    try:
        descriptors: MolecularDescriptorsDict = {
            "mw": round(float(Descriptors.MolWt(mol)), 2),  # type: ignore
            "logp": round(float(Descriptors.MolLogP(mol)), 2),  # type: ignore
            "hbd": int(Descriptors.NumHDonors(mol)),  # type: ignore
            "hba": int(Descriptors.NumHAcceptors(mol)),  # type: ignore
            "tpsa": round(float(Descriptors.TPSA(mol)), 2),  # type: ignore
            "rot_bonds": int(Descriptors.NumRotatableBonds(mol)),  # type: ignore
            "qed": round(float(QED.qed(mol)), 3),
            "rings": int(CalcNumRings(mol)),
            "aromatic_rings": int(CalcNumAromaticRings(mol)),
            "fsp3": round(float(CalcFractionCSP3(mol)), 3),
            "complexity": round(float(BertzCT(mol)), 1),
            "formula": str(CalcMolFormula(mol)),
        }
        log_structured(
            logger,
            10,
            "Descriptors calculated successfully",
            mw=descriptors["mw"],
            logp=descriptors["logp"],
            qed=descriptors["qed"],
        )
        return descriptors
    except Exception as e:
        log_structured(logger, 40, "Descriptor calculation failure", error=str(e))
        raise RDKitCalculationError(f"Error calculating properties: {e}") from e

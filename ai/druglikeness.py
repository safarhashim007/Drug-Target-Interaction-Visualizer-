"""
Drug-likeness evaluation engine.

Evaluates Lipinski's Rule of Five, Veber's Filter, Ghose Filter, and QED score.
"""

from typing import Any, TypedDict

from rdkit.Chem import (
    QED,  # type: ignore
    Descriptors,  # type: ignore
)
from rdkit.Chem.Crippen import MolMR  # type: ignore

from utils.logger import get_logger, log_structured
from utils.profiler import profile_function

logger = get_logger(__name__)


class RuleResult(TypedDict):
    """Result of a single drug-likeness rule evaluation."""

    passes: bool
    violations: int


class DrugLikenessDict(TypedDict):
    """Complete drug-likeness evaluation output dictionary."""

    lipinski: RuleResult
    veber: RuleResult
    ghose: RuleResult
    qed: float


def check_lipinski(mol: Any) -> RuleResult:
    """
    Evaluate Lipinski's Rule of Five.

    Criteria:
    - MW <= 500
    - LogP <= 5
    - HBD <= 5
    - HBA <= 10

    Passes if violations <= 1 (or 0 according to strict filter; violations count returned).
    """
    mw = float(Descriptors.MolWt(mol))  # type: ignore
    logp = float(Descriptors.MolLogP(mol))  # type: ignore
    hbd = int(Descriptors.NumHDonors(mol))  # type: ignore
    hba = int(Descriptors.NumHAcceptors(mol))  # type: ignore

    violations = 0
    if mw > 500:
        violations += 1
    if logp > 5:
        violations += 1
    if hbd > 5:
        violations += 1
    if hba > 10:
        violations += 1

    return {"passes": violations <= 1, "violations": violations}


def check_veber(mol: Any) -> RuleResult:
    """
    Evaluate Veber's Filter for oral bioavailability.

    Criteria:
    - Rotatable Bonds <= 10
    - TPSA <= 140 Å²
    """
    rot_bonds = int(Descriptors.NumRotatableBonds(mol))  # type: ignore
    tpsa = float(Descriptors.TPSA(mol))  # type: ignore

    violations = 0
    if rot_bonds > 10:
        violations += 1
    if tpsa > 140:
        violations += 1

    return {"passes": violations == 0, "violations": violations}


def check_ghose(mol: Any) -> RuleResult:
    """
    Evaluate Ghose Filter for drug-likeness.

    Criteria:
    - 160 <= MW <= 480
    - -0.4 <= LogP <= 5.6
    - 40 <= Molar Refractivity (MR) <= 130
    - 20 <= Heavy Atom Count <= 70
    """
    mw = float(Descriptors.MolWt(mol))  # type: ignore
    logp = float(Descriptors.MolLogP(mol))  # type: ignore
    mr = float(MolMR(mol))  # type: ignore
    heavy_atoms = int(mol.GetNumHeavyAtoms())

    violations = 0
    if not (160 <= mw <= 480):
        violations += 1
    if not (-0.4 <= logp <= 5.6):
        violations += 1
    if not (40 <= mr <= 130):
        violations += 1
    if not (20 <= heavy_atoms <= 70):
        violations += 1

    return {"passes": violations == 0, "violations": violations}


def calculate_qed(mol: Any) -> float:
    """Calculate Quantitative Estimate of Drug-likeness (QED) score."""
    return round(float(QED.qed(mol)), 2)  # type: ignore


@profile_function(operation="evaluate_drug_likeness")
def evaluate_drug_likeness(mol: Any) -> DrugLikenessDict:
    """
    Perform complete drug-likeness assessment on a molecule.

    Args:
        mol: RDKit Mol object.

    Returns:
        DrugLikenessDict containing lipinski, veber, ghose, and qed.
    """
    lipinski = check_lipinski(mol)
    veber = check_veber(mol)
    ghose = check_ghose(mol)
    qed_score = calculate_qed(mol)

    result: DrugLikenessDict = {
        "lipinski": lipinski,
        "veber": veber,
        "ghose": ghose,
        "qed": qed_score,
    }

    log_structured(
        logger, 10, "Drug-likeness evaluated", lipinski_pass=lipinski["passes"], qed=qed_score
    )
    return result

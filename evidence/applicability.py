"""
Applicability Domain (AD) Evaluation Engine for Small-Molecule Chemical Space.

Determines whether a small molecule falls within the valid, well-calibrated applicability
domain of small-molecule drug discovery models without mutating the raw prediction.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional
from rdkit import Chem  # type: ignore
from rdkit.Chem import Descriptors  # type: ignore
from evidence.models import ApplicabilityDomainResult, ApplicabilityDomainStatus
from services.descriptor_service import calculate_descriptors, parse_smiles


# ── Canonical Small-Molecule Drug Chemical Space Boundaries ───────────────────
# Reference Envelope calibrated on DrugBank / ChEMBL approved small-molecule therapeutics
MW_MIN: float = 120.0
MW_OPTIMAL_MAX: float = 650.0
MW_EXTREME_MAX: float = 900.0

LOGP_MIN: float = -3.0
LOGP_OPTIMAL_MAX: float = 6.0
LOGP_EXTREME_MAX: float = 8.5

TPSA_MAX_OPTIMAL: float = 180.0
TPSA_MAX_EXTREME: float = 240.0

HBD_MAX_OPTIMAL: int = 6
HBD_MAX_EXTREME: int = 10

HBA_MAX_OPTIMAL: int = 12
HBA_MAX_EXTREME: int = 16

ROTATABLE_BONDS_OPTIMAL: int = 12
ROTATABLE_BONDS_EXTREME: int = 18

HEAVY_ATOMS_MIN: int = 8
HEAVY_ATOMS_MAX: int = 65


def evaluate_applicability_domain(
    mol_or_smiles: Any,
    descriptors: Optional[Dict[str, Any]] = None,
) -> ApplicabilityDomainResult:
    """
    Evaluate if a chemical structure lies within the valid Applicability Domain (AD).

    Args:
        mol_or_smiles: RDKit Mol object or SMILES string.
        descriptors: Pre-computed descriptors dictionary (optional).

    Returns:
        ApplicabilityDomainResult object containing status, confidence modifier, domain score,
        and specific boundary violations.
    """
    try:
        if isinstance(mol_or_smiles, str):
            mol = parse_smiles(mol_or_smiles)
        else:
            mol = mol_or_smiles
    except Exception:
        return ApplicabilityDomainResult(
            status=ApplicabilityDomainStatus.UNKNOWN,
            confidence_modifier=0.50,
            domain_score=30.0,
            violations=["Unparseable or chemically invalid molecular structure."],
            properties_evaluated={},
            interpretation="Molecule structure could not be parsed into a standard chemical graph.",
        )

    if mol is None:
        return ApplicabilityDomainResult(
            status=ApplicabilityDomainStatus.UNKNOWN,
            confidence_modifier=0.50,
            domain_score=30.0,
            violations=["Null molecular entity."],
            properties_evaluated={},
            interpretation="Missing molecular structure.",
        )

    # 1. Compute Descriptors if not provided
    desc = descriptors if descriptors is not None else calculate_descriptors(mol)

    mw = float(desc.get("mw", Descriptors.MolWt(mol)))  # type: ignore
    logp = float(desc.get("logp", Descriptors.MolLogP(mol)))  # type: ignore
    tpsa = float(desc.get("tpsa", Descriptors.TPSA(mol)))  # type: ignore
    hbd = int(desc.get("hbd", Descriptors.NumHDonors(mol)))  # type: ignore
    hba = int(desc.get("hba", Descriptors.NumHAcceptors(mol)))  # type: ignore
    rot = int(desc.get("rot_bonds", Descriptors.NumRotatableBonds(mol)))  # type: ignore
    fsp3 = float(desc.get("fsp3", getattr(Descriptors, "FractionCSP3", lambda m: 0.0)(mol)))  # type: ignore
    heavy_atoms = int(desc.get("heavy_atoms", mol.GetNumHeavyAtoms()))

    # 2. Check Allowed Elements (Standard medicinal chemistry set)
    allowed_atomic_numbers = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}  # H, B, C, N, O, F, Si, P, S, Cl, Br, I
    unusual_elements = [
        atom.GetSymbol() for atom in mol.GetAtoms() if atom.GetAtomicNum() not in allowed_atomic_numbers
    ]

    violations: List[str] = []
    extreme_violations: List[str] = []

    # Molecular Weight
    if mw < MW_MIN:
        violations.append(f"Low molecular weight (MW = {mw:.1f} < {MW_MIN} Da): Small fragment outside typical lead space.")
    elif mw > MW_EXTREME_MAX:
        extreme_violations.append(f"Extreme molecular weight (MW = {mw:.1f} > {MW_EXTREME_MAX} Da): Exceeds small-molecule chemical space.")
    elif mw > MW_OPTIMAL_MAX:
        violations.append(f"Elevated molecular weight (MW = {mw:.1f} > {MW_OPTIMAL_MAX} Da): At upper boundary of drug space.")

    # LogP Lipophilicity
    if logp < LOGP_MIN:
        violations.append(f"Extreme hydrophilicity (LogP = {logp:.2f} < {LOGP_MIN}): Risk of rapid clearance and poor cell permeability.")
    elif logp > LOGP_EXTREME_MAX:
        extreme_violations.append(f"Extreme lipophilicity (LogP = {logp:.2f} > {LOGP_EXTREME_MAX}): High risk of aggregation and non-specific binding.")
    elif logp > LOGP_OPTIMAL_MAX:
        violations.append(f"High lipophilicity (LogP = {logp:.2f} > {LOGP_OPTIMAL_MAX}): Upper boundary of oral bioavailability.")

    # Polar Surface Area (TPSA)
    if tpsa > TPSA_MAX_EXTREME:
        extreme_violations.append(f"Excessive polar surface area (TPSA = {tpsa:.1f} > {TPSA_MAX_EXTREME} Å²).")
    elif tpsa > TPSA_MAX_OPTIMAL:
        violations.append(f"High polar surface area (TPSA = {tpsa:.1f} > {TPSA_MAX_OPTIMAL} Å²).")

    # Rotatable Bonds
    if rot > ROTATABLE_BONDS_EXTREME:
        extreme_violations.append(f"Excessive flexibility ({rot} rotatable bonds > {ROTATABLE_BONDS_EXTREME}).")
    elif rot > ROTATABLE_BONDS_OPTIMAL:
        violations.append(f"High conformational flexibility ({rot} rotatable bonds > {ROTATABLE_BONDS_OPTIMAL}).")

    # Heavy Atoms
    if heavy_atoms < HEAVY_ATOMS_MIN:
        violations.append(f"Too few heavy atoms ({heavy_atoms} < {HEAVY_ATOMS_MIN}).")
    elif heavy_atoms > HEAVY_ATOMS_MAX:
        violations.append(f"High heavy atom count ({heavy_atoms} > {HEAVY_ATOMS_MAX}).")

    # Unusual Elements
    if unusual_elements:
        extreme_violations.append(f"Contains non-standard drug elements ({', '.join(set(unusual_elements))}).")

    # 3. Classify Domain Status & Compute Score
    total_violations = len(violations)
    total_extreme = len(extreme_violations)
    all_violations = extreme_violations + violations

    if total_extreme > 0 or total_violations >= 3:
        status = ApplicabilityDomainStatus.OUT_OF_DOMAIN
        confidence_modifier = 0.55
        domain_score = max(10.0, 50.0 - 15.0 * total_extreme - 10.0 * total_violations)
        interpretation = (
            f"Out of Applicability Domain: Compound exhibits {total_extreme + total_violations} chemical space "
            f"boundary deviations. Predictions should be interpreted with caution."
        )
    elif total_violations >= 1:
        status = ApplicabilityDomainStatus.NEAR_DOMAIN_BOUNDARY
        confidence_modifier = 0.85
        domain_score = max(55.0, 90.0 - 12.0 * total_violations)
        interpretation = (
            f"Near Applicability Boundary: Minor deviations in chemical space ({', '.join(all_violations[:1])}). "
            f"Model predictions remain applicable with moderate confidence."
        )
    else:
        status = ApplicabilityDomainStatus.IN_DOMAIN
        confidence_modifier = 1.00
        domain_score = 100.0
        interpretation = "Well-calibrated: Candidate strictly conforms to small-molecule therapeutic chemical space."

    properties_evaluated = {
        "mw": mw,
        "logp": logp,
        "tpsa": tpsa,
        "hbd": hbd,
        "hba": hba,
        "rotatable_bonds": rot,
        "fsp3": round(fsp3, 3),
        "heavy_atoms": heavy_atoms,
        "unusual_elements": list(set(unusual_elements)),
    }

    return ApplicabilityDomainResult(
        status=status,
        confidence_modifier=confidence_modifier,
        domain_score=round(domain_score, 1),
        violations=all_violations,
        properties_evaluated=properties_evaluated,
        interpretation=interpretation,
    )

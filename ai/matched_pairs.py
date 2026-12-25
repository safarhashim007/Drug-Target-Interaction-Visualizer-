"""
Matched Molecular Pair Analysis (MMPA) Engine.

Identifies single-step molecular transformations (e.g. H->F, OH->NH2),
calculates property deltas, and estimates activity changes.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List

from rdkit import Chem  # type: ignore
from rdkit.Chem import Descriptors  # type: ignore
from rdkit.DataStructs import TanimotoSimilarity  # type: ignore

from ai.similarity import generate_fingerprint  # type: ignore
from services.descriptor_service import parse_smiles
from utils.logger import get_logger, log_structured
from utils.profiler import profile_function

logger = get_logger(__name__)


@dataclass
class MolecularTransformation:
    """Represents a chemical transformation rule."""

    name: str
    from_smarts: str
    to_smarts: str
    category: str  # "Halogenation" | "Bioisostere" | "Polarity" | "Ring"
    expected_logp_delta: float
    expected_mw_delta: float
    expected_potency_delta: float


@dataclass
class MatchedPair:
    """A pair of molecules differing by a single defined transformation."""

    original_smiles: str
    modified_smiles: str
    transformation_name: str
    category: str
    similarity_score: float
    property_delta: Dict[str, float]
    estimated_activity_delta: float
    is_valid_molecule: bool


# ── Transformation Catalog ────────────────────────────────────────────────────
_TRANSFORMATION_CATALOG: List[MolecularTransformation] = [
    MolecularTransformation(
        name="H → F",
        from_smarts="[c;H1]",
        to_smarts="c(F)",
        category="Halogenation",
        expected_logp_delta=0.14,
        expected_mw_delta=18.0,
        expected_potency_delta=0.3,
    ),
    MolecularTransformation(
        name="H → Cl",
        from_smarts="[c;H1]",
        to_smarts="c(Cl)",
        category="Halogenation",
        expected_logp_delta=0.60,
        expected_mw_delta=34.5,
        expected_potency_delta=0.4,
    ),
    MolecularTransformation(
        name="H → CH3",
        from_smarts="[c;H1]",
        to_smarts="c(C)",
        category="Alkylation",
        expected_logp_delta=0.50,
        expected_mw_delta=14.0,
        expected_potency_delta=0.2,
    ),
    MolecularTransformation(
        name="OH → NH2",
        from_smarts="[OX2H]",
        to_smarts="[NX3H2]",
        category="Bioisostere",
        expected_logp_delta=-0.3,
        expected_mw_delta=-1.0,
        expected_potency_delta=0.1,
    ),
    MolecularTransformation(
        name="COOH → Tetrazole",
        from_smarts="[CX3](=O)[OX2H1]",
        to_smarts="c1nnn[nH]1",
        category="Bioisostere",
        expected_logp_delta=-0.5,
        expected_mw_delta=24.0,
        expected_potency_delta=0.5,
    ),
    MolecularTransformation(
        name="Phenyl → Pyridine",
        from_smarts="c1ccccc1",
        to_smarts="c1ncccc1",
        category="Ring Replacement",
        expected_logp_delta=-0.8,
        expected_mw_delta=1.0,
        expected_potency_delta=0.0,
    ),
]


def _compute_quick_desc(mol: Any) -> Dict[str, float]:
    """Compute basic descriptors for delta analysis."""
    return {
        "mw": float(Descriptors.MolWt(mol)),  # type: ignore
        "logp": float(Descriptors.MolLogP(mol)),  # type: ignore
        "tpsa": float(Descriptors.TPSA(mol)),  # type: ignore
        "hbd": float(Descriptors.NumHDonors(mol)),  # type: ignore
        "hba": float(Descriptors.NumHAcceptors(mol)),  # type: ignore
    }


@profile_function(operation="analyze_matched_pairs")
def analyze_matched_pairs(smiles: str) -> List[Dict[str, Any]]:
    """
    Perform Matched Molecular Pair Analysis on a query SMILES string.

    Applies defined single-step transformations to generate structural analogs
    and computes property deltas.
    """
    mol = parse_smiles(smiles)
    base_desc = _compute_quick_desc(mol)
    fp_orig = generate_fingerprint(mol)

    matched_pairs: List[MatchedPair] = []

    for trans in _TRANSFORMATION_CATALOG:
        try:
            pattern = Chem.MolFromSmarts(trans.from_smarts)
            replace_patt = Chem.MolFromSmarts(trans.to_smarts)
            if pattern is None or replace_patt is None:
                continue

            if not mol.HasSubstructMatch(pattern):
                continue

            # Apply transformation
            products = Chem.ReplaceSubstructs(mol, pattern, replace_patt)

            if not products:
                continue

            for prod in products:
                try:
                    Chem.SanitizeMol(prod)
                    mod_smiles = Chem.MolToSmiles(prod)
                    if mod_smiles == smiles:
                        continue

                    mod_desc = _compute_quick_desc(prod)
                    fp_mod = generate_fingerprint(prod)

                    sim = round(float(TanimotoSimilarity(fp_orig, fp_mod)), 4)

                    deltas = {k: round(mod_desc[k] - base_desc[k], 2) for k in base_desc}

                    pair = MatchedPair(
                        original_smiles=smiles,
                        modified_smiles=mod_smiles,
                        transformation_name=trans.name,
                        category=trans.category,
                        similarity_score=sim,
                        property_delta=deltas,
                        estimated_activity_delta=trans.expected_potency_delta,
                        is_valid_molecule=True,
                    )
                    matched_pairs.append(pair)
                except Exception as err:
                    logger.debug("Skipping invalid matched-pair candidate: %s", type(err).__name__)
                    continue
        except Exception as err:
            logger.debug(f"Transformation {trans.name} failed: {err}")

    matched_pairs.sort(key=lambda x: x.similarity_score, reverse=True)

    result = [
        {
            "original_smiles": p.original_smiles,
            "modified_smiles": p.modified_smiles,
            "transformation_name": p.transformation_name,
            "category": p.category,
            "similarity_score": p.similarity_score,
            "property_delta": p.property_delta,
            "estimated_activity_delta": p.estimated_activity_delta,
            "is_valid_molecule": p.is_valid_molecule,
        }
        for p in matched_pairs[:10]
    ]

    log_structured(
        logger, 20, "MMP analysis complete", smiles_len=len(smiles), pair_count=len(result)
    )
    return result

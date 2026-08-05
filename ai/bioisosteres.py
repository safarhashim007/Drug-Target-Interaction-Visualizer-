"""
Bioisostere Replacement Engine.

Suggests bioisosteric functional group replacements (OH, amide, ester, carboxyl,
halogens, phenyl, heterocycles, sulfonamide) with expected potency, ADMET,
and synthetic complexity impacts.
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from typing import Any, Dict, List, Optional

from ai.functional_groups import detect_functional_groups
from services.descriptor_service import parse_smiles
from utils.logger import get_logger, log_structured
from utils.metrics import BIOISOSTERE_LATENCY
from utils.profiler import profile_function

logger = get_logger(__name__)


@dataclass
class ReplacementSuggestion:
    """Detailed bioisosteric replacement recommendation."""

    original_group: str
    original_smarts: str
    replacement: str
    replacement_smarts: str
    category: str  # "Classic" | "Non-Classic" | "Ring Isostere"
    expected_potency_impact: str  # "Maintained" | "Improved" | "Reduced"
    expected_logp_delta: float
    expected_solubility_impact: str  # "Improved" | "Maintained" | "Reduced"
    synthetic_complexity: str  # "Simple" | "Moderate" | "Complex"
    confidence: float
    rationale: str


# ── Bioisostere Replacements Catalog ──────────────────────────────────────────
_BIOISOSTERE_CATALOG: Dict[str, List[ReplacementSuggestion]] = {
    "Carboxylic Acid": [
        ReplacementSuggestion(
            original_group="Carboxylic Acid (-COOH)",
            original_smarts="[CX3](=O)[OX2H1]",
            replacement="Tetrazole",
            replacement_smarts="c1nnn[nH]1",
            category="Classic",
            expected_potency_impact="Maintained",
            expected_logp_delta=-0.5,
            expected_solubility_impact="Improved",
            synthetic_complexity="Moderate",
            confidence=0.88,
            rationale="Tetrazole mimics COOH pKa (~4.5) while increasing lipophilicity and membrane permeability.",
        ),
        ReplacementSuggestion(
            original_group="Carboxylic Acid (-COOH)",
            original_smarts="[CX3](=O)[OX2H1]",
            replacement="Acylsulfonamide",
            replacement_smarts="[CX3](=O)[NX3H][SX4](=O)(=O)",
            category="Non-Classic",
            expected_potency_impact="Improved",
            expected_logp_delta=0.2,
            expected_solubility_impact="Maintained",
            synthetic_complexity="Simple",
            confidence=0.82,
            rationale="Acylsulfonamide retains acidic NH while offering additional H-bond acceptor interactions.",
        ),
    ],
    "Ester": [
        ReplacementSuggestion(
            original_group="Ester (-COOR)",
            original_smarts="[CX3](=[OX1])[OX2][CX4]",
            replacement="Amide (-CONHR)",
            replacement_smarts="[CX3](=[OX1])[NX3H]",
            category="Classic",
            expected_potency_impact="Maintained",
            expected_logp_delta=-0.4,
            expected_solubility_impact="Improved",
            synthetic_complexity="Simple",
            confidence=0.92,
            rationale="Amides provide metabolic resistance against esterase cleavage in vivo.",
        ),
        ReplacementSuggestion(
            original_group="Ester (-COOR)",
            original_smarts="[CX3](=[OX1])[OX2][CX4]",
            replacement="1,2,4-Oxadiazole",
            replacement_smarts="c1nc(C)no1",
            category="Non-Classic",
            expected_potency_impact="Improved",
            expected_logp_delta=0.1,
            expected_solubility_impact="Maintained",
            synthetic_complexity="Moderate",
            confidence=0.85,
            rationale="Oxadiazole ring acts as a rigid ester bioisostere resistant to enzymatic hydrolysis.",
        ),
    ],
    "Alcohol": [
        ReplacementSuggestion(
            original_group="Hydroxyl (-OH)",
            original_smarts="[OX2H]",
            replacement="Fluorine (-F)",
            replacement_smarts="[F]",
            category="Classic",
            expected_potency_impact="Maintained",
            expected_logp_delta=0.3,
            expected_solubility_impact="Maintained",
            synthetic_complexity="Simple",
            confidence=0.86,
            rationale="Fluorine acts as a hydrogen bond acceptor while blocking metabolic glucuronidation.",
        ),
        ReplacementSuggestion(
            original_group="Hydroxyl (-OH)",
            original_smarts="[OX2H]",
            replacement="Amino (-NH2)",
            replacement_smarts="[NX3H2]",
            category="Classic",
            expected_potency_impact="Improved",
            expected_logp_delta=-0.3,
            expected_solubility_impact="Improved",
            synthetic_complexity="Simple",
            confidence=0.80,
            rationale="Amino group provides stronger H-bond donor capacity at biological pH.",
        ),
    ],
    "Phenol": [
        ReplacementSuggestion(
            original_group="Phenol (-OH)",
            original_smarts="c[OX2H]",
            replacement="Fluorine (-F)",
            replacement_smarts="c(F)",
            category="Classic",
            expected_potency_impact="Maintained",
            expected_logp_delta=0.3,
            expected_solubility_impact="Maintained",
            synthetic_complexity="Simple",
            confidence=0.86,
            rationale="Fluorine blocks phenolic O-glucuronidation and CYP oxidation.",
        ),
    ],
    "Aromatic Ring": [
        ReplacementSuggestion(
            original_group="Phenyl Ring",
            original_smarts="c1ccccc1",
            replacement="Pyridine Ring",
            replacement_smarts="c1ncccc1",
            category="Ring Isostere",
            expected_potency_impact="Maintained",
            expected_logp_delta=-0.8,
            expected_solubility_impact="Improved",
            synthetic_complexity="Simple",
            confidence=0.90,
            rationale="Pyridine nitrogen introduces a hydrogen bond acceptor and dramatically improves aqueous solubility.",
        ),
    ],
}


@profile_function(operation="suggest_bioisosteres")
def suggest_bioisosteres(smiles: str, target_groups: Optional[List[str]] = None) -> Dict[str, Any]:
    """
    Generate bioisosteric replacement suggestions for detected functional groups.

    Args:
        smiles: Validated SMILES representation of query compound.
        target_groups: Optional list of specific functional group keys to target.
    """
    t0 = time.time()
    mol = parse_smiles(smiles)
    detected = detect_functional_groups(mol)

    suggestions: List[ReplacementSuggestion] = []

    for group in detected:
        if target_groups and group not in target_groups:
            continue
        if group in _BIOISOSTERE_CATALOG:
            suggestions.extend(_BIOISOSTERE_CATALOG[group])

    # Default fallback suggestions if no specific group matched
    if not suggestions:
        suggestions.append(
            ReplacementSuggestion(
                original_group="Generic Aromatic CH",
                original_smarts="[c;H1]",
                replacement="Fluorine (-F)",
                replacement_smarts="c(F)",
                category="Classic",
                expected_potency_impact="Maintained",
                expected_logp_delta=0.14,
                expected_solubility_impact="Maintained",
                synthetic_complexity="Simple",
                confidence=0.85,
                rationale="Aromatic fluorination improves metabolic stability against CYP oxidation.",
            )
        )

    ranked = sorted(suggestions, key=lambda s: s.confidence, reverse=True)
    elapsed = time.time() - t0
    BIOISOSTERE_LATENCY.observe(elapsed)

    summary_text = (
        f"Generated {len(suggestions)} bioisosteric replacement suggestions for "
        f"{len(detected)} detected functional groups in the query compound."
    )

    log_structured(
        logger,
        20,
        "Bioisostere suggestions generated",
        smiles_len=len(smiles),
        count=len(suggestions),
    )

    return {
        "query_smiles": smiles,
        "detected_groups": detected,
        "suggestions": [s.__dict__ for s in suggestions],
        "ranked_suggestions": [s.__dict__ for s in ranked],
        "summary": summary_text,
    }

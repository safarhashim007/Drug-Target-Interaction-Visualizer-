"""
Deterministic AI scientific explanation engine.

Generates evidence-based, factual chemical summaries synthesizing molecular descriptors,
drug-likeness rule evaluations, functional group profiles, and similarity matches.
"""

from typing import Any, Dict, List

from utils.logger import get_logger
from utils.profiler import profile_function

logger = get_logger(__name__)


@profile_function(operation="generate_ai_summary")
def generate_ai_summary(
    descriptors: Dict[str, Any],
    drug_likeness: Dict[str, Any],
    functional_groups: List[str],
    similar_compounds: List[Dict[str, Any]],
) -> str:
    """
    Generate a factual, evidence-based scientific summary of the molecule.

    Args:
        descriptors: Molecular descriptors dictionary (mw, logp, qed, etc.).
        drug_likeness: Drug-likeness evaluations (lipinski, veber, ghose, qed).
        functional_groups: List of detected functional group names.
        similar_compounds: List of reference compound similarity scores.

    Returns:
        Structured human-readable scientific summary string.
    """
    sentences: List[str] = []

    # 1. Lipinski & Drug-likeness Rule sentence
    lipinski = drug_likeness.get("lipinski", {})
    violations = lipinski.get("violations", 0)
    passes_lipinski = lipinski.get("passes", True)

    if passes_lipinski and violations == 0:
        sentences.append("This compound satisfies Lipinski's Rule of Five with zero violations.")
    elif passes_lipinski:
        sentences.append(
            f"This compound satisfies Lipinski's Rule of Five with {violations} minor violation."
        )
    else:
        sentences.append(
            f"This compound fails Lipinski's Rule of Five with {violations} violations."
        )

    # 2. QED & Physicochemical score sentence
    qed = drug_likeness.get("qed", descriptors.get("qed", 0.0))
    mw = descriptors.get("mw", 0.0)
    logp = descriptors.get("logp", 0.0)

    if qed >= 0.67:
        sentences.append(
            f"Its high QED score of {qed} indicates favorable drug-like properties "
            f"(MW: {mw} g/mol, LogP: {logp})."
        )
    elif qed >= 0.35:
        sentences.append(
            f"Its moderate QED score of {qed} reflects balanced physicochemical properties "
            f"(MW: {mw} g/mol, LogP: {logp})."
        )
    else:
        sentences.append(
            f"Its QED score of {qed} suggests non-standard drug-like parameters "
            f"(MW: {mw} g/mol, LogP: {logp})."
        )

    # 3. Functional groups sentence
    if functional_groups:
        groups_str = ", ".join(functional_groups[:4])
        if len(functional_groups) > 4:
            groups_str += f" and {len(functional_groups) - 4} other groups"
        sentences.append(
            f"The presence of structural motifs such as {groups_str} suggests active binding capability "
            f"and synthetic versatility."
        )
    else:
        sentences.append(
            "The molecule features a simple hydrocarbon framework with minimal polar functionality."
        )

    # 4. Reference compound similarity sentence
    if similar_compounds:
        top_match = similar_compounds[0]
        score = top_match.get("score", 0.0)
        name = top_match.get("name", "")
        if score >= 0.70:
            sentences.append(
                f"Structurally, it exhibits high structural similarity to {name} (Tanimoto score: {score})."
            )
        elif score >= 0.35:
            sentences.append(
                f"Structurally, it shares structural features with {name} (Tanimoto score: {score})."
            )
        else:
            sentences.append(
                f"It possesses a distinct chemical scaffold, showing low similarity to common reference drugs "
                f"(top match: {name} at {score})."
            )

    return " ".join(sentences)

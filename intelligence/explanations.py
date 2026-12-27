"""Evidence-labelled explanations for exploratory MIIS scores."""

from typing import Dict, List

from intelligence.models import ComponentScore, PenaltyDeduction


def generate_explanations(
    components: Dict[str, ComponentScore],
    penalties: List[PenaltyDeduction],
    final_score: float,
    confidence: float,
    target_symbol: str,
) -> List[str]:
    explanations: List[str] = []
    for key, label in [
        ("binding_affinity", "Binding affinity"),
        ("docking_quality", "Docking"),
        ("admet_safety", "ADMET"),
    ]:
        component = components.get(key)
        if component is None or component.status in {"Unevaluated", "Inferred Baseline"}:
            explanations.append(
                f"{label}: not evaluated. An internal baseline is not experimental evidence."
            )
        else:
            explanations.append(
                f"{label}: supplied computational screen contributes {component.normalized_score:.1f}/100. "
                "This does not establish measured binding, a native docking execution, toxicity or safety."
            )
    descriptor = components.get("drug_likeness")
    if descriptor:
        raw = descriptor.raw_value if isinstance(descriptor.raw_value, dict) else {}
        qed = raw.get("qed")
        detail = f" QED = {qed:.2f}." if isinstance(qed, (int, float)) else ""
        explanations.append(
            f"Descriptor-derived drug-likeness component: {descriptor.normalized_score:.1f}/100.{detail} "
            "Rule compliance does not demonstrate efficacy or clinical suitability."
        )
    explanations.append(
        f"Heuristic confidence: {round(confidence * 100)}%. "
        "This is not a calibrated probability of target engagement or assay success."
    )
    return explanations

"""
Counterfactual Target Panel Selector for the Counterfactual Target Specificity Engine (CTSE).

Selects biologically related targets (same pharmacological class) and unrelated control targets
(orthogonal pharmacological classes) from the curated target repository.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Tuple
from ai.target_database import TARGET_DATABASE, list_known_targets
from intelligence.target_profiles import TARGET_SYMBOL_MAPPING, TargetClass, resolve_target_class


# Curated representative baseline targets across pharmacological families
DEFAULT_CROSS_FAMILY_CONTROLS: Dict[TargetClass, List[str]] = {
    TargetClass.KINASE: ["EGFR", "HER2", "BRAF", "ABL1", "CDK2"],
    TargetClass.GPCR: ["DRD2", "HTR2A", "ADRB2", "OPRM1"],
    TargetClass.ENZYME: ["COX2", "CA2", "ACHE", "DHFR"],
    TargetClass.PROTEASE: ["BACE1", "REN", "MMP9"],
    TargetClass.ION_CHANNEL: ["KCNH2", "SCN5A", "GABRA1"],
    TargetClass.NUCLEAR_RECEPTOR: ["ESR1", "PPARG", "AR"],
}


def get_counterfactual_panel(
    requested_target_symbol: str,
    max_related: int = 4,
    max_unrelated: int = 6,
    custom_target_db: Optional[Dict] = None,
) -> Tuple[str, List[Dict[str, str]], List[Dict[str, str]]]:
    """
    Select related counterfactual targets and unrelated background controls for a requested target.

    Args:
        requested_target_symbol: Gene symbol of the target being evaluated (e.g. 'EGFR').
        max_related: Max number of related targets to select.
        max_unrelated: Max number of unrelated background control targets to select.
        custom_target_db: Optional override target database.

    Returns:
        Tuple of (target_class_name, list_of_related_targets_meta, list_of_unrelated_targets_meta).
    """
    symbol_clean = (requested_target_symbol or "EGFR").strip().upper()
    db = custom_target_db if custom_target_db is not None else TARGET_DATABASE

    # 1. Resolve Target Class of the requested target
    target_class = resolve_target_class(symbol_clean, db.get(symbol_clean))
    target_class_name = target_class.value

    # 2. Extract all known targets from target database
    all_targets = list_known_targets()

    related_targets: List[Dict[str, str]] = []
    unrelated_by_class: Dict[TargetClass, List[Dict[str, str]]] = {
        cls: [] for cls in TargetClass if cls != TargetClass.GENERIC and cls != target_class
    }

    for t in all_targets:
        sym = t["symbol"].upper()
        if sym == symbol_clean:
            continue

        t_cls = resolve_target_class(sym, db.get(sym))

        if t_cls == target_class:
            related_targets.append(t)
        elif t_cls in unrelated_by_class:
            unrelated_by_class[t_cls].append(t)

    # 3. If related targets from DB are fewer than max_related, check DEFAULT_CROSS_FAMILY_CONTROLS
    if len(related_targets) < max_related and target_class in DEFAULT_CROSS_FAMILY_CONTROLS:
        for sym in DEFAULT_CROSS_FAMILY_CONTROLS[target_class]:
            if sym != symbol_clean and not any(r["symbol"].upper() == sym for r in related_targets):
                if sym in db:
                    info = db[sym]
                    related_targets.append({
                        "symbol": sym,
                        "name": info.get("name", sym),
                        "family": info.get("family", target_class.value),
                        "uniprot_id": info.get("uniprot_id", ""),
                        "disease": info.get("disease", ""),
                    })

    # Limit related targets
    selected_related = related_targets[:max_related]

    # 4. Select balanced unrelated targets across diverse classes (round-robin)
    selected_unrelated: List[Dict[str, str]] = []
    classes_to_sample = [cls for cls in unrelated_by_class.keys() if unrelated_by_class[cls]]

    idx = 0
    while len(selected_unrelated) < max_unrelated and classes_to_sample:
        for cls in list(classes_to_sample):
            if unrelated_by_class[cls]:
                selected_unrelated.append(unrelated_by_class[cls].pop(0))
                if len(selected_unrelated) >= max_unrelated:
                    break
            else:
                classes_to_sample.remove(cls)
        idx += 1
        if idx > 10:  # safety break
            break

    # Fallback fill for unrelated if still empty
    if len(selected_unrelated) < 3:
        for cls, syms in DEFAULT_CROSS_FAMILY_CONTROLS.items():
            if cls != target_class:
                for sym in syms:
                    if sym in db and not any(u["symbol"].upper() == sym for u in selected_unrelated):
                        info = db[sym]
                        selected_unrelated.append({
                            "symbol": sym,
                            "name": info.get("name", sym),
                            "family": info.get("family", cls.value),
                            "uniprot_id": info.get("uniprot_id", ""),
                            "disease": info.get("disease", ""),
                        })
                        if len(selected_unrelated) >= max_unrelated:
                            break

    return target_class_name, selected_related, selected_unrelated

"""
Service layer coordinator for Counterfactual Target Specificity Engine (CTSE) and Evidence Reporting.
"""

from __future__ import annotations

from typing import Any, Dict, Optional
from evidence.agreement import evaluate_cross_modal_agreement
from evidence.applicability import evaluate_applicability_domain
from evidence.provenance import (
    build_admet_provenance,
    build_affinity_provenance,
    build_ctse_provenance,
    build_descriptors_provenance,
    build_docking_provenance,
)
from evidence.reliability import calculate_evidence_reliability
from services.descriptor_service import parse_smiles
from specificity.counterfactuals import evaluate_ctse


def analyze_target_specificity(
    smiles: str,
    target: str = "EGFR",
    compound_name: Optional[str] = None,
    max_related: int = 4,
    max_unrelated: int = 6,
    requested_affinity: Optional[float] = None,
) -> Dict[str, Any]:
    """Execute CTSE specificity analysis and attach provenance metadata."""
    ctse_res = evaluate_ctse(
        smiles=smiles,
        requested_target=target,
        compound_name=compound_name,
        max_related=max_related,
        max_unrelated=max_unrelated,
        requested_affinity_override=requested_affinity,
        use_cache=True,
        parallel=True,
    )

    provenance = build_ctse_provenance()
    payload = ctse_res.to_dict()
    payload["provenance"] = provenance.to_dict()
    return payload


def evaluate_evidence_quality(
    smiles: str,
    target: str = "EGFR",
    affinity_data: Optional[Dict[str, Any]] = None,
    docking_data: Optional[Dict[str, Any]] = None,
    admet_data: Optional[Dict[str, Any]] = None,
    descriptors: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Execute comprehensive evidence provenance, applicability domain, and concordance assessment."""
    # 1. Applicability Domain
    ad_res = evaluate_applicability_domain(smiles, descriptors)

    # 2. Provenance and Grounded Reliability
    aff_prov = build_affinity_provenance(affinity_data)
    aff_rel, aff_rationale = calculate_evidence_reliability(aff_prov, ad_res)

    dock_prov = build_docking_provenance(docking_data)
    dock_rel, dock_rationale = calculate_evidence_reliability(dock_prov, ad_res)

    admet_prov = build_admet_provenance(admet_data)
    admet_rel, admet_rationale = calculate_evidence_reliability(admet_prov, ad_res)

    desc_prov = build_descriptors_provenance()
    desc_rel, desc_rationale = calculate_evidence_reliability(desc_prov, ad_res)

    # 3. CTSE Specificity
    ctse_res = evaluate_ctse(
        smiles=smiles,
        requested_target=target,
        use_cache=True,
        parallel=True,
    )

    # 4. Cross-Modal Agreement
    agreement = evaluate_cross_modal_agreement(
        affinity_data=affinity_data,
        docking_data=docking_data,
        msi_result=ctse_res.msi,
        admet_data=admet_data,
    )

    records = {
        "binding_affinity": {
            "provenance": aff_prov.to_dict(),
            "reliability": aff_rel,
            "reliability_rationale": aff_rationale,
        },
        "docking": {
            "provenance": dock_prov.to_dict(),
            "reliability": dock_rel,
            "reliability_rationale": dock_rationale,
        },
        "admet": {
            "provenance": admet_prov.to_dict(),
            "reliability": admet_rel,
            "reliability_rationale": admet_rationale,
        },
        "descriptors": {
            "provenance": desc_prov.to_dict(),
            "reliability": desc_rel,
            "reliability_rationale": desc_rationale,
        },
    }

    # Overall reliability average across available modalities
    valid_rels = [r["reliability"] for r in records.values() if r["reliability"] is not None]
    overall_rel = round(sum(valid_rels) / len(valid_rels), 2) if valid_rels else 0.70

    return {
        "compound_smiles": smiles,
        "target": target,
        "applicability_domain": ad_res.to_dict(),
        "cross_modal_agreement": agreement.to_dict(),
        "specificity": ctse_res.msi.to_dict(),
        "evidence_records": records,
        "overall_reliability": overall_rel,
        "has_fallbacks": any(r["provenance"]["is_fallback"] for r in records.values()),
        "fallback_modalities": [k for k, r in records.items() if r["provenance"]["is_fallback"]],
    }

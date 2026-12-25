"""
Candidate prioritization and multi-compound comparative ranking engine for Molevia AI.

Evaluates batches of small-molecule drug candidates against a therapeutic target protein,
computes their individual MIIS scores, and ranks them by overall priority and confidence.
"""

import math
from typing import Any, Dict, List, Optional

from intelligence.models import PrioritizedCandidate
from intelligence.scoring import calculate_miis


def prioritize_candidates(
    candidates: List[Dict[str, Any]],
    target_symbol: str = "EGFR",
    version: str = "MIIS-1.1",
) -> List[PrioritizedCandidate]:
    """
    Rank and prioritize a batch of analyzed small-molecule candidates against a target.

    Args:
        candidates: List of candidate dicts. Each dict should contain:
            - 'smiles' or 'compound_smiles': SMILES representation
            - 'name' or 'compound_name' (optional): Drug name
            - 'analysis_results' (optional): Pre-computed analysis payload containing
              affinity, docking, admet, descriptors, druglikeness.
              If not provided, candidate dict keys are inspected directly.
        target_symbol: Target gene symbol (default: 'EGFR').
        version: Scoring methodology version ('MIIS-1.0' or 'MIIS-1.1'). Default: 'MIIS-1.1'.

    Returns:
        Sorted list of PrioritizedCandidate instances (highest MIIS score first).
    """
    evaluated_candidates: List[PrioritizedCandidate] = []

    for idx, cand in enumerate(candidates):
        from services.descriptor_service import parse_smiles, calculate_descriptors
        from utils.exceptions import ValidationError

        if not isinstance(cand, dict):
            raise ValidationError("Each candidate must be an object.")
        smiles = cand.get("smiles") or cand.get("compound_smiles") or ""
        name = cand.get("name") or cand.get("compound_name") or f"Candidate {idx + 1}"
        if not isinstance(smiles, str) or not smiles.strip():
            raise ValidationError("Each candidate requires a non-empty SMILES string.")
        mol = parse_smiles(smiles.strip())
        analysis = cand.get("analysis_results")
        if analysis is None:
            analysis = cand
        if not isinstance(analysis, dict):
            raise ValidationError("Candidate analysis_results must be an object.")

        affinity_data = analysis.get("affinity") or analysis.get("binding_affinity") or cand.get("affinity")
        docking_data = analysis.get("docking") or cand.get("docking")
        admet_data = analysis.get("admet") or cand.get("admet")
        descriptors = analysis.get("descriptors") or cand.get("descriptors")
        druglikeness_eval = analysis.get("druglikeness") or cand.get("druglikeness")
        target_data = analysis.get("target_data") or cand.get("target_data")

        if not descriptors and "mw" in analysis:
            descriptors = analysis
        if descriptors is None or descriptors == {}:
            descriptors = calculate_descriptors(mol)
        else:
            if not isinstance(descriptors, dict) or not all(
                isinstance(value, (int, float)) and math.isfinite(value)
                for key, value in descriptors.items() if key in {
                    "mw", "logp", "qed", "tpsa", "hbd", "hba", "rot_bonds"
                }
            ):
                raise ValidationError("Supplied numeric descriptors must be finite.")
            # Preserve supplied evidence; calculate only the missing properties.
            descriptors = {**calculate_descriptors(mol), **descriptors}

        miis_result = calculate_miis(
            affinity_data=affinity_data,
            docking_data=docking_data,
            admet_data=admet_data,
            descriptors=descriptors,
            druglikeness_eval=druglikeness_eval,
            target_data=target_data,
            target_symbol=target_symbol,
            compound_smiles=smiles,
            compound_name=name,
            version=version,
        )

        evaluated_candidates.append(
            PrioritizedCandidate(
                rank=0,  # Will be assigned after sorting
                compound_name=name,
                compound_smiles=smiles,
                target_symbol=target_symbol.strip().upper(),
                miis=miis_result,
            )
        )

    # Sort descending by final MIIS score, then by confidence
    evaluated_candidates.sort(
        key=lambda c: (c.miis.score, c.miis.confidence),
        reverse=True,
    )

    # Assign sequential ranks (1-indexed)
    for rank_idx, candidate in enumerate(evaluated_candidates, start=1):
        previous = evaluated_candidates[rank_idx - 2] if rank_idx > 1 else None
        candidate.rank = previous.rank if previous and (
            candidate.miis.score, candidate.miis.confidence
        ) == (previous.miis.score, previous.miis.confidence) else rank_idx

    return evaluated_candidates

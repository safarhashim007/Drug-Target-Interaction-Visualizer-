"""
Molevia Interaction Intelligence Score (MIIS) — Proprietary Computational Intelligence Layer.

Versions:
- MIIS-1.0: Generic multi-modal additive scoring (reproducible baseline)
- MIIS-1.1: Target-aware hierarchical evidence fusion and gating (enhanced model)

Author: Molevia AI Molecular Intelligence Laboratory
"""

from intelligence.decision_engine import (
    DecisionAction,
    DecisionStatus,
    ScientificDecision,
    generate_scientific_decision,
)
from intelligence.models import (
    CandidatePriority,
    ComponentScore,
    MIISScoreResult,
    PenaltyDeduction,
    PrioritizedCandidate,
    ScoringVersion,
)
from intelligence.prioritization import prioritize_candidates
from intelligence.scoring import (
    MIIS_VERSION,
    THRESHOLD_HIGH,
    THRESHOLD_LOW,
    THRESHOLD_MODERATE,
    WEIGHT_ADMET_SAFETY,
    WEIGHT_BINDING_AFFINITY,
    WEIGHT_DOCKING_QUALITY,
    WEIGHT_DRUG_LIKENESS,
    WEIGHT_TARGET_CONFIDENCE,
    calculate_miis,
    classify_priority,
)
from intelligence.target_profiles import (
    TargetClass,
    TargetClassProfile,
    get_target_profile,
    resolve_target_class,
)

__all__ = [
    "calculate_miis",
    "prioritize_candidates",
    "generate_scientific_decision",
    "ScientificDecision",
    "DecisionAction",
    "DecisionStatus",
    "MIISScoreResult",
    "PrioritizedCandidate",
    "CandidatePriority",
    "ComponentScore",
    "PenaltyDeduction",
    "ScoringVersion",
    "TargetClass",
    "TargetClassProfile",
    "resolve_target_class",
    "get_target_profile",
    "MIIS_VERSION",
    "WEIGHT_BINDING_AFFINITY",
    "WEIGHT_DOCKING_QUALITY",
    "WEIGHT_ADMET_SAFETY",
    "WEIGHT_DRUG_LIKENESS",
    "WEIGHT_TARGET_CONFIDENCE",
    "THRESHOLD_HIGH",
    "THRESHOLD_MODERATE",
    "THRESHOLD_LOW",
    "classify_priority",
]

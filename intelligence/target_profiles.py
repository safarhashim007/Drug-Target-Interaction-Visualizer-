"""
Target-Class Profiles and Biophysical Calibration Engine for MIIS-1.1.

Defines target super-families, biophysical property windows, engagement gate parameters,
and hierarchical weighting distributions for target-aware candidate scoring.
"""

from dataclasses import dataclass
from enum import Enum
from typing import Any, Dict, Optional


class TargetClass(str, Enum):
    """Target protein pharmacological super-families."""
    KINASE = "KINASE"
    GPCR = "GPCR"
    PROTEASE = "PROTEASE"
    ENZYME = "ENZYME"
    ION_CHANNEL = "ION_CHANNEL"
    NUCLEAR_RECEPTOR = "NUCLEAR_RECEPTOR"
    GENERIC = "GENERIC"


@dataclass(frozen=True)
class TargetClassProfile:
    """Biophysical property envelope and calibrated fusion parameters for a target class."""
    target_class: TargetClass
    description: str
    engagement_weight: float        # alpha: Weight of Target Engagement Pillar [0.0, 1.0]
    quality_weight: float           # beta: Weight of Molecular Quality Pillar [0.0, 1.0]
    aff_weight_in_eng: float        # Relative weight of sequence affinity in Engagement [0.0, 1.0]
    dock_weight_in_eng: float       # Relative weight of docking in Engagement [0.0, 1.0]
    admet_weight_in_qual: float     # Relative weight of ADMET in Quality [0.0, 1.0]
    dl_weight_in_qual: float        # Relative weight of Drug-likeness in Quality [0.0, 1.0]
    target_conf_weight_in_qual: float # Relative weight of Target Curation in Quality [0.0, 1.0]
    pkd_cutoff: float               # pKd threshold for sigmoid engagement gate
    dock_cutoff: float              # Docking energy (kcal/mol) threshold for engagement gate
    max_mw_optimal: float           # Optimal MW upper bound (g/mol)
    max_mw_allowed: float           # Permissible MW ceiling before steep penalty (g/mol)
    max_rotbonds_optimal: int       # Optimal rotatable bonds ceiling
    max_rotbonds_allowed: int       # Permissible rotatable bonds ceiling
    logp_min: float                 # Lower bound of optimal LogP
    logp_max: float                 # Upper bound of optimal LogP


# ── Known Target Symbol to Class Registry ──────────────────────────────────────
TARGET_SYMBOL_MAPPING: Dict[str, TargetClass] = {
    # Protein Kinases (Tyrosine & Serine/Threonine)
    "EGFR": TargetClass.KINASE,
    "HER2": TargetClass.KINASE,
    "ERBB2": TargetClass.KINASE,
    "ABL1": TargetClass.KINASE,
    "BRAF": TargetClass.KINASE,
    "MET": TargetClass.KINASE,
    "ALK": TargetClass.KINASE,
    "SRC": TargetClass.KINASE,
    "JAK1": TargetClass.KINASE,
    "JAK2": TargetClass.KINASE,
    "JAK3": TargetClass.KINASE,
    "CDK2": TargetClass.KINASE,
    "CDK4": TargetClass.KINASE,
    "CDK6": TargetClass.KINASE,
    "BTK": TargetClass.KINASE,
    "MAPK1": TargetClass.KINASE,
    "MAPK14": TargetClass.KINASE,
    "KDR": TargetClass.KINASE,
    "FLT3": TargetClass.KINASE,

    # G-Protein Coupled Receptors (GPCRs)
    "DRD2": TargetClass.GPCR,
    "DRD1": TargetClass.GPCR,
    "DRD3": TargetClass.GPCR,
    "HTR2A": TargetClass.GPCR,
    "5HT2A": TargetClass.GPCR,
    "ADRB2": TargetClass.GPCR,
    "OPRM1": TargetClass.GPCR,
    "CHRM1": TargetClass.GPCR,
    "CNR1": TargetClass.GPCR,
    "ADORA2A": TargetClass.GPCR,

    # Proteases
    "BACE1": TargetClass.PROTEASE,
    "BACE2": TargetClass.PROTEASE,
    "REN": TargetClass.PROTEASE,
    "F2": TargetClass.PROTEASE,
    "F10": TargetClass.PROTEASE,
    "MMP9": TargetClass.PROTEASE,
    "MMP2": TargetClass.PROTEASE,
    "CASP3": TargetClass.PROTEASE,

    # Enzymes / Oxidoreductases / Transferases
    "COX1": TargetClass.ENZYME,
    "COX2": TargetClass.ENZYME,
    "PTGS1": TargetClass.ENZYME,
    "PTGS2": TargetClass.ENZYME,
    "DHFR": TargetClass.ENZYME,
    "CA2": TargetClass.ENZYME,
    "HMGCR": TargetClass.ENZYME,
    "PDE5A": TargetClass.ENZYME,
    "ACHE": TargetClass.ENZYME,

    # Ion Channels
    "KCNH2": TargetClass.ION_CHANNEL,
    "HERG": TargetClass.ION_CHANNEL,
    "SCN5A": TargetClass.ION_CHANNEL,
    "CACNA1C": TargetClass.ION_CHANNEL,
    "GABRA1": TargetClass.ION_CHANNEL,

    # Nuclear Receptors
    "ESR1": TargetClass.NUCLEAR_RECEPTOR,
    "AR": TargetClass.NUCLEAR_RECEPTOR,
    "PPARG": TargetClass.NUCLEAR_RECEPTOR,
    "NR3C1": TargetClass.NUCLEAR_RECEPTOR,
}


# ── Calibrated Target Class Profiles ──────────────────────────────────────────
TARGET_PROFILES: Dict[TargetClass, TargetClassProfile] = {
    TargetClass.KINASE: TargetClassProfile(
        target_class=TargetClass.KINASE,
        description="Protein Kinase ATP-pocket and allosteric clefts (Type I, I½, II)",
        engagement_weight=0.60,
        quality_weight=0.40,
        aff_weight_in_eng=0.55,
        dock_weight_in_eng=0.45,
        admet_weight_in_qual=0.45,
        dl_weight_in_qual=0.35,
        target_conf_weight_in_qual=0.20,
        pkd_cutoff=6.5,
        dock_cutoff=-8.0,
        max_mw_optimal=580.0,
        max_mw_allowed=660.0,
        max_rotbonds_optimal=10,
        max_rotbonds_allowed=13,
        logp_min=1.0,
        logp_max=5.5,
    ),
    TargetClass.GPCR: TargetClassProfile(
        target_class=TargetClass.GPCR,
        description="Class A/B G-Protein Coupled Receptors transmembrane binding pocket",
        engagement_weight=0.55,
        quality_weight=0.45,
        aff_weight_in_eng=0.50,
        dock_weight_in_eng=0.50,
        admet_weight_in_qual=0.45,
        dl_weight_in_qual=0.35,
        target_conf_weight_in_qual=0.20,
        pkd_cutoff=6.2,
        dock_cutoff=-7.8,
        max_mw_optimal=520.0,
        max_mw_allowed=580.0,
        max_rotbonds_optimal=9,
        max_rotbonds_allowed=12,
        logp_min=0.8,
        logp_max=5.2,
    ),
    TargetClass.PROTEASE: TargetClassProfile(
        target_class=TargetClass.PROTEASE,
        description="Aspartyl, Serine, and Cysteine Protease catalytic active sites",
        engagement_weight=0.55,
        quality_weight=0.45,
        aff_weight_in_eng=0.55,
        dock_weight_in_eng=0.45,
        admet_weight_in_qual=0.45,
        dl_weight_in_qual=0.35,
        target_conf_weight_in_qual=0.20,
        pkd_cutoff=6.5,
        dock_cutoff=-8.2,
        max_mw_optimal=620.0,
        max_mw_allowed=720.0,
        max_rotbonds_optimal=12,
        max_rotbonds_allowed=15,
        logp_min=0.5,
        logp_max=5.0,
    ),
    TargetClass.ENZYME: TargetClassProfile(
        target_class=TargetClass.ENZYME,
        description="Classical metabolic enzymes, oxidoreductases, and transferases",
        engagement_weight=0.50,
        quality_weight=0.50,
        aff_weight_in_eng=0.50,
        dock_weight_in_eng=0.50,
        admet_weight_in_qual=0.45,
        dl_weight_in_qual=0.35,
        target_conf_weight_in_qual=0.20,
        pkd_cutoff=6.0,
        dock_cutoff=-7.5,
        max_mw_optimal=480.0,
        max_mw_allowed=540.0,
        max_rotbonds_optimal=8,
        max_rotbonds_allowed=11,
        logp_min=0.5,
        logp_max=4.8,
    ),
    TargetClass.ION_CHANNEL: TargetClassProfile(
        target_class=TargetClass.ION_CHANNEL,
        description="Voltage-gated and ligand-gated ion channel pore blockers",
        engagement_weight=0.50,
        quality_weight=0.50,
        aff_weight_in_eng=0.50,
        dock_weight_in_eng=0.50,
        admet_weight_in_qual=0.50,
        dl_weight_in_qual=0.30,
        target_conf_weight_in_qual=0.20,
        pkd_cutoff=6.0,
        dock_cutoff=-7.5,
        max_mw_optimal=500.0,
        max_mw_allowed=560.0,
        max_rotbonds_optimal=8,
        max_rotbonds_allowed=11,
        logp_min=0.5,
        logp_max=4.5,
    ),
    TargetClass.NUCLEAR_RECEPTOR: TargetClassProfile(
        target_class=TargetClass.NUCLEAR_RECEPTOR,
        description="Steroid and non-steroid nuclear hormone receptor ligand binding domains",
        engagement_weight=0.55,
        quality_weight=0.45,
        aff_weight_in_eng=0.50,
        dock_weight_in_eng=0.50,
        admet_weight_in_qual=0.45,
        dl_weight_in_qual=0.35,
        target_conf_weight_in_qual=0.20,
        pkd_cutoff=6.5,
        dock_cutoff=-8.0,
        max_mw_optimal=500.0,
        max_mw_allowed=560.0,
        max_rotbonds_optimal=8,
        max_rotbonds_allowed=11,
        logp_min=1.5,
        logp_max=5.5,
    ),
    TargetClass.GENERIC: TargetClassProfile(
        target_class=TargetClass.GENERIC,
        description="Generic target baseline profile",
        engagement_weight=0.55,
        quality_weight=0.45,
        aff_weight_in_eng=0.55,
        dock_weight_in_eng=0.45,
        admet_weight_in_qual=0.45,
        dl_weight_in_qual=0.35,
        target_conf_weight_in_qual=0.20,
        pkd_cutoff=6.0,
        dock_cutoff=-7.5,
        max_mw_optimal=500.0,
        max_mw_allowed=550.0,
        max_rotbonds_optimal=10,
        max_rotbonds_allowed=12,
        logp_min=0.0,
        logp_max=5.0,
    ),
}


def resolve_target_class(
    target_symbol: str, target_metadata: Optional[Dict[str, Any]] = None
) -> TargetClass:
    """
    Resolve target protein pharmacological super-family from symbol or metadata.

    Args:
        target_symbol: Target gene symbol (e.g. 'EGFR', 'COX2', 'DRD2').
        target_metadata: Optional dictionary with UniProt metadata or protein family info.

    Returns:
        TargetClass enum member.
    """
    sym = (target_symbol or "").strip().upper()

    # 1. Direct symbol registry lookup
    if sym in TARGET_SYMBOL_MAPPING:
        return TARGET_SYMBOL_MAPPING[sym]

    # 2. Check metadata fields if present
    if target_metadata:
        desc = (target_metadata.get("description", "") + " " + target_metadata.get("name", "")).lower()
        if "kinase" in desc:
            return TargetClass.KINASE
        if "g-protein" in desc or "gpcr" in desc or "receptor" in desc:
            return TargetClass.GPCR
        if "protease" in desc or "peptidase" in desc:
            return TargetClass.PROTEASE
        if "channel" in desc:
            return TargetClass.ION_CHANNEL
        if "enzyme" in desc or "oxygenase" in desc or "synthase" in desc:
            return TargetClass.ENZYME

    # 3. Heuristic substring matching on symbol
    if sym.startswith(("CDK", "JAK", "MAPK", "PAK", "EGFR", "ERBB", "FGFR", "PDGFR", "VEGFR")):
        return TargetClass.KINASE
    if sym.startswith(("DRD", "HTR", "ADR", "CNR", "OPR", "CHRM")):
        return TargetClass.GPCR
    if sym.startswith(("CASP", "MMP", "BACE", "ADAM")):
        return TargetClass.PROTEASE
    if sym.startswith(("KCN", "SCN", "CACN", "GABR")):
        return TargetClass.ION_CHANNEL

    return TargetClass.GENERIC


def get_target_profile(
    target_symbol: str, target_metadata: Optional[Dict[str, Any]] = None
) -> TargetClassProfile:
    """Retrieve full calibrated biophysical profile for a target."""
    t_class = resolve_target_class(target_symbol, target_metadata)
    return TARGET_PROFILES.get(t_class, TARGET_PROFILES[TargetClass.GENERIC])

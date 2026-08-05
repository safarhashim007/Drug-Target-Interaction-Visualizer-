"""
Drug-target interaction prediction service.

Contains the heuristic-based interaction detection logic that analyzes
molecular structure (atomic elements, aromaticity, halogens) to predict
potential target binding classes.

NOTE: This is a rule-based heuristic system. Version 3.0 will replace
this with a trained Graph Neural Network (GNN) or DeepDTA model.
"""

from typing import Any, List, Literal, TypedDict

from utils.logger import get_logger, log_structured
from utils.profiler import profile_function

logger = get_logger(__name__)


ConfidenceLevel = Literal["high", "med", "low"]


class TargetDict(TypedDict):
    """Typed dictionary representing a predicted target interaction."""

    name: str
    cls: str
    aff: float
    conf: ConfidenceLevel
    col: str
    desc: str
    conf_desc: str


@profile_function(operation="detect_interactions")
def detect_interactions(mol: Any) -> List[TargetDict]:
    """
    Analyze an RDKit Mol object to predict potential target interaction classes.

    Rules:
        - Nitrogen/Oxygen atoms → H-Bond Dependent Targets (Kinases/Receptors)
        - ≥4 Carbon atoms → Lipophilic Pockets (GPCR)
        - Halogen atoms (F, Cl, Br, I) → Halogen-binding Sites (Enzyme)
        - Aromatic atoms → Aromatic Stacking Targets (Transcription Factor)
        - No matches → Low Specificity fallback

    Args:
        mol: RDKit Mol object.

    Returns:
        List of TargetDict interaction items.
    """
    targets: List[TargetDict] = []

    # Check for Oxygen (8) or Nitrogen (7) atoms
    has_h_bond_acceptor_donor = any(atom.GetAtomicNum() in (7, 8) for atom in mol.GetAtoms())
    if has_h_bond_acceptor_donor:
        targets.append(
            {
                "name": "H-Bond Dependent Targets",
                "cls": "Kinases / Receptors",
                "aff": 0.65,
                "conf": "med",
                "col": "#378ADD",
                "desc": (
                    "Targets containing polar amino acid residues (like Ser, Thr, Asn) "
                    "in their active sites that strongly coordinate with the molecule's "
                    "Nitrogen or Oxygen atoms via hydrogen bonds."
                ),
                "conf_desc": (
                    "Presence of generic H-bond donors/acceptors indicates binding "
                    "potential, but exact 3D spatial alignment determines true selectivity."
                ),
            }
        )

    # Check for Carbon chains or non-polar groups
    carbon_count = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 6)
    if carbon_count >= 4:
        targets.append(
            {
                "name": "Lipophilic Pockets",
                "cls": "GPCR",
                "aff": 0.55,
                "conf": "med",
                "col": "#1D9E75",
                "desc": (
                    "Deep hydrophobic cavities typically found in G-protein coupled "
                    "receptors (GPCRs) that accommodate the carbon framework via "
                    "favorable van der Waals interactions."
                ),
                "conf_desc": (
                    "Sufficient carbon skeleton size confirms fit into lipophilic "
                    "regions, though flexible chains may lead to multi-target promiscuity."
                ),
            }
        )

    # Check for halogens for halogen bonding
    has_halogen = any(atom.GetAtomicNum() in (9, 17, 35, 53) for atom in mol.GetAtoms())
    if has_halogen:
        targets.append(
            {
                "name": "Halogen-binding Sites",
                "cls": "Enzyme",
                "aff": 0.75,
                "conf": "high",
                "col": "#D85A30",
                "desc": (
                    "Specific enzymatic pockets where highly directional halogen bonds "
                    "interact strongly with Lewis bases (e.g., protein backbone carbonyl "
                    "oxygens)."
                ),
                "conf_desc": (
                    "Halogens form exceptionally specific and highly directional "
                    "interactions, strongly anchoring the drug to target enzyme "
                    "active sites."
                ),
            }
        )

    # Check for aromatic rings for Pi-Pi stacking
    has_aromatic = any(atom.GetIsAromatic() for atom in mol.GetAtoms())
    if has_aromatic:
        targets.append(
            {
                "name": "Aromatic Stacking Targets",
                "cls": "Transcription Factor",
                "aff": 0.45,
                "conf": "low",
                "col": "#7F77DD",
                "desc": (
                    "Planar binding interfaces facilitating parallel or T-shaped π-π "
                    "stacking interactions with aromatic protein residues (Phe, Tyr, Trp)."
                ),
                "conf_desc": (
                    "Aromatic rings are extremely common structural motifs; true binding "
                    "requires specific flanking residues to prevent steric clashes."
                ),
            }
        )

    if not targets:
        targets.append(
            {
                "name": "Low Specificity",
                "cls": "Various",
                "aff": 0.20,
                "conf": "low",
                "col": "#9c9a92",
                "desc": (
                    "Lacks highly distinct functional binding handles, leading to "
                    "transient or non-specific surface interactions."
                ),
                "conf_desc": (
                    "Absence of strong electrostatic anchors or defined lipophilic "
                    "cores reduces selective binding probability."
                ),
            }
        )

    log_structured(logger, 10, "Target interactions detected", target_count=len(targets))
    return targets

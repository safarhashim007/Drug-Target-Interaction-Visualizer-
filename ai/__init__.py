"""
Molecular, ADMET, Virtual Screening, Molecular Docking, Knowledge Graph & MD AI Package.

Provides high-level entry points:
- analyze_molecular_intelligence()
- predict_admet()
- predict_binding_affinity()
- screen_compound()
- dock_molecule()
- repurpose_drug()
- simulate_complex()
"""

from typing import Any, Dict

from ai.admet import generate_admet_summary
from ai.binding_affinity import generate_affinity_summary, predict_binding_affinity
from ai.bioisosteres import suggest_bioisosteres
from ai.disease_database import get_disease_db
from ai.docking import AutoDockVinaEngine, DockingEngine, dock_molecule, generate_docking_summary
from ai.drug_database import get_drug_db
from ai.druglikeness import evaluate_drug_likeness
from ai.explanation import generate_ai_summary
from ai.functional_groups import detect_functional_groups
from ai.graph_builder import get_global_knowledge_graph
from ai.inference import predict_admet
from ai.lead_optimization import optimize_lead
from ai.ligand_preparation import prepare_ligand_3d
from ai.matched_pairs import analyze_matched_pairs
from ai.molecular_dynamics import simulate_complex
from ai.pathways import get_pathway_db
from ai.physchem_optimizer import generate_medchem_recommendations
from ai.pose_analysis import analyze_pose
from ai.protein import analyze_protein, parse_fasta, validate_protein_sequence
from ai.protein_embeddings import generate_protein_embedding
from ai.protein_preparation import prepare_receptor
from ai.protein_structure import download_structure, parse_pdb
from ai.repurposing import repurpose_drug
from ai.sar import analyze_sar
from ai.scaffold import analyze_scaffold
from ai.similarity import search_reference_similarity
from ai.stability import calculate_stability_score
from ai.target_database import get_target_fasta, get_target_info, list_known_targets
from ai.trajectory import TrajectoryAnalyzer
from ai.virtual_screening import generate_polypharmacology_summary, screen_compound
from services import descriptor_service
from utils.logger import get_logger, log_structured
from utils.profiler import profile_function

logger = get_logger(__name__)


@profile_function(operation="analyze_molecular_intelligence")
def analyze_molecular_intelligence(smiles: str) -> Dict[str, Any]:
    """
    Perform complete molecular intelligence analysis on a SMILES string.

    Args:
        smiles: Validated SMILES representation of a molecule.

    Returns:
        Dict with keys: descriptors, drug_likeness, functional_groups,
        similar_compounds, ai_summary.
    """
    mol = descriptor_service.parse_smiles(smiles)
    descriptors = descriptor_service.calculate_descriptors(mol)
    drug_likeness = evaluate_drug_likeness(mol)
    functional_groups = detect_functional_groups(mol)
    similar_compounds = search_reference_similarity(mol)
    ai_summary = generate_ai_summary(
        descriptors, drug_likeness, functional_groups, similar_compounds
    )

    result: Dict[str, Any] = {
        "descriptors": descriptors,
        "drug_likeness": drug_likeness,
        "functional_groups": functional_groups,
        "similar_compounds": similar_compounds,
        "ai_summary": ai_summary,
    }

    log_structured(
        logger,
        20,
        "Molecular intelligence analysis complete",
        smiles_len=len(smiles),
        top_sim=similar_compounds[0]["name"] if similar_compounds else None,
    )
    return result


__all__ = [
    "analyze_molecular_intelligence",
    "predict_admet",
    "generate_admet_summary",
    "predict_binding_affinity",
    "generate_affinity_summary",
    "screen_compound",
    "generate_polypharmacology_summary",
    "dock_molecule",
    "generate_docking_summary",
    "repurpose_drug",
    "simulate_complex",
    "calculate_stability_score",
    "analyze_sar",
    "analyze_matched_pairs",
    "analyze_scaffold",
    "suggest_bioisosteres",
    "generate_medchem_recommendations",
    "optimize_lead",
    "TrajectoryAnalyzer",
    "get_global_knowledge_graph",
    "get_drug_db",
    "get_disease_db",
    "get_pathway_db",
    "DockingEngine",
    "AutoDockVinaEngine",
    "download_structure",
    "parse_pdb",
    "prepare_ligand_3d",
    "prepare_receptor",
    "analyze_pose",
    "analyze_protein",
    "parse_fasta",
    "validate_protein_sequence",
    "generate_protein_embedding",
    "get_target_fasta",
    "get_target_info",
    "list_known_targets",
]

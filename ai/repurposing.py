"""
AI-Assisted Drug Repurposing Engine Orchestration.

Integrates drug discovery lookups, virtual screening target predictions, Knowledge
Graph network traversal, multi-vector disease ranking, and deterministic evidence
generation into a unified drug repurposing workflow.
"""

from typing import Any, Dict, Optional

from ai.drug_database import get_drug_db
from ai.evidence import generate_repurposing_evidence
from ai.graph_builder import get_global_knowledge_graph
from ai.graph_ranking import rank_candidate_diseases
from ai.knowledge_graph import Edge, EdgeProvenance, GraphBackend, Node
from ai.virtual_screening import screen_compound
from utils.logger import get_logger, log_structured
from utils.profiler import profile_function

logger = get_logger(__name__)


@profile_function(operation="repurpose_drug")
def repurpose_drug(
    drug_input: str,
    top_n: int = 5,
    backend: Optional[GraphBackend] = None,
) -> Dict[str, Any]:
    """
    Perform AI-assisted drug repurposing analysis for a drug name or SMILES string.

    Args:
        drug_input: Drug title (e.g. 'Aspirin') or valid SMILES representation.
        top_n: Maximum number of top candidate disease indications to return (default 5).
        backend: Optional custom GraphBackend instance (defaults to global Knowledge Graph).

    Returns:
        Dict containing resolved drug properties, ranked candidate diseases, and summary report.
    """
    if backend is None:
        backend = get_global_knowledge_graph()

    drug_db = get_drug_db()
    query_str = drug_input.strip()

    # 1. Resolve Drug Entry or Dynamic Molecular Input
    drug_record = drug_db.get_drug(query_str)
    drug_name: str
    drug_smiles: str
    drug_mechanism: str
    is_approved: bool

    if drug_record:
        drug_name = drug_record.name
        drug_smiles = drug_record.smiles
        drug_mechanism = drug_record.mechanism
        is_approved = drug_record.approved
        drug_node_id = f"DRUG:{drug_name}"
    else:
        # Check if query is SMILES or unknown compound
        drug_name = "Novel Molecule / Query Compound"
        drug_smiles = query_str
        drug_mechanism = "Predicted target modulation via polypharmacology virtual screening."
        is_approved = False
        drug_node_id = f"DRUG:{drug_name}"

        # Dynamically insert novel compound node into graph backend
        if not backend.has_node(drug_node_id):
            backend.add_node(
                Node(
                    node_id=drug_node_id,
                    node_type="Drug",
                    name=drug_name,
                    properties={
                        "smiles": drug_smiles,
                        "mechanism": drug_mechanism,
                        "approved": is_approved,
                    },
                )
            )

        # Run virtual screening against 50-target panel to infer target interactions
        try:
            screening_res = screen_compound(drug_smiles, top_n=5)
            for target_hit in screening_res.get("top_targets", []):
                t_symbol = target_hit.get("symbol")
                if t_symbol:
                    t_node_id = f"TARGET:{t_symbol}"
                    if not backend.has_node(t_node_id):
                        backend.add_node(
                            Node(
                                node_id=t_node_id,
                                node_type="Target",
                                name=t_symbol,
                                properties={"symbol": t_symbol},
                            )
                        )
                    backend.add_edge(
                        Edge(
                            source_id=drug_node_id,
                            target_id=t_node_id,
                            edge_type="Drug->Target",
                            properties={"affinity": target_hit.get("affinity", 0.0)},
                            provenance=EdgeProvenance(
                                source="Virtual Screening Engine (v3.3)",
                                evidence_type="predicted_binding",
                                confidence=target_hit.get("confidence", 0.8),
                            ),
                        )
                    )
        except Exception as err:
            log_structured(
                logger,
                30,
                "Dynamic virtual screening inference fallback",
                error=str(err),
            )

    # 2. Execute Graph Ranking Algorithm for Candidate Diseases
    candidate_diseases = rank_candidate_diseases(
        drug_node_id=drug_node_id,
        backend=backend,
        top_n=top_n,
    )

    # 3. Generate Scientific Evidence Report
    summary = generate_repurposing_evidence(
        drug_name=drug_name,
        drug_mechanism=drug_mechanism,
        top_candidates=candidate_diseases,
    )

    drug_info: Dict[str, Any] = {
        "name": drug_name,
        "smiles": drug_smiles,
        "mechanism": drug_mechanism,
        "approved": is_approved,
    }
    if drug_record:
        drug_info["atc_class"] = drug_record.atc_class
        drug_info["synonyms"] = drug_record.synonyms
        drug_info["known_targets"] = drug_record.targets
        drug_info["known_indications"] = drug_record.indications

    result: Dict[str, Any] = {
        "drug": drug_info,
        "candidate_diseases": candidate_diseases,
        "summary": summary,
    }

    log_structured(
        logger,
        20,
        "Drug repurposing analysis complete",
        drug=drug_name,
        top_candidate=candidate_diseases[0]["name"] if candidate_diseases else None,
        top_confidence=candidate_diseases[0]["confidence"] if candidate_diseases else 0.0,
    )

    return result

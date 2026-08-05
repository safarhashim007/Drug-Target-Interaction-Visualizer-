"""
Modular Biomedical Knowledge Graph Ranking Algorithm and Ensemble Scorer.

Ranks candidate disease repurposing indications using a weighted ensemble of:
- Target Overlap Scorer (0.30)
- Pathway Overlap Scorer (0.25)
- Graph Distance Scorer (0.20)
- Clinical Evidence Scorer (0.15)
- Publication Scorer (0.10)
"""

from abc import ABC, abstractmethod
from dataclasses import dataclass
from typing import Any, Dict, List, Optional

from ai.graph_algorithms import shortest_path
from ai.knowledge_graph import GraphBackend, Node


@dataclass
class ScoreBreakdown:
    """Individual evidence score component breakdown."""

    target_overlap: float
    pathway_overlap: float
    graph_distance: float
    clinical_evidence: float
    publication_evidence: float
    total_confidence: float
    evidence_score: float


class BaseScorer(ABC):
    """Abstract base class for disease ranking evidence scorers."""

    @abstractmethod
    def score(self, drug_node: Node, disease_node: Node, backend: GraphBackend) -> float:
        """Calculate evidence score [0.0 - 1.0]."""
        pass


class TargetOverlapScorer(BaseScorer):
    """Evaluates target protein overlap between drug mechanisms and disease drivers."""

    def score(self, drug_node: Node, disease_node: Node, backend: GraphBackend) -> float:
        drug_targets = set(
            n.name for n in backend.get_neighbors(drug_node.node_id, node_type="Target")
        )
        disease_targets = set(
            n.name for n in backend.get_neighbors(disease_node.node_id, node_type="Target")
        )

        if not drug_targets or not disease_targets:
            return 0.0

        intersection = drug_targets.intersection(disease_targets)
        union = drug_targets.union(disease_targets)

        # Jaccard index + overlap bonus
        jaccard = len(intersection) / float(len(union))
        overlap_ratio = len(intersection) / float(min(len(drug_targets), len(disease_targets)))

        return round(0.5 * jaccard + 0.5 * overlap_ratio, 4)


class PathwayOverlapScorer(BaseScorer):
    """Evaluates biological pathway cascade alignment."""

    def score(self, drug_node: Node, disease_node: Node, backend: GraphBackend) -> float:
        drug_targets = backend.get_neighbors(drug_node.node_id, node_type="Target")
        drug_pathways: set[str] = set()
        for t in drug_targets:
            pw_list = backend.get_neighbors(t.node_id, node_type="Pathway")
            drug_pathways.update(p.name for p in pw_list)

        disease_pathways = set(
            p.name for p in backend.get_neighbors(disease_node.node_id, node_type="Pathway")
        )

        if not drug_pathways or not disease_pathways:
            return 0.0

        shared = drug_pathways.intersection(disease_pathways)
        if not shared:
            return 0.0

        return round(len(shared) / float(max(len(drug_pathways), len(disease_pathways))), 4)


class GraphDistanceScorer(BaseScorer):
    """Evaluates topological proximity and shortest path distance in the knowledge graph."""

    def score(self, drug_node: Node, disease_node: Node, backend: GraphBackend) -> float:
        sp = shortest_path(backend, drug_node.node_id, disease_node.node_id)
        if not sp:
            return 0.0

        path_length = len(sp) - 1
        if path_length == 1:
            return 1.0  # Direct existing indication edge
        elif path_length == 2:
            return 0.85  # Connected via shared target or pathway
        elif path_length == 3:
            return 0.60
        elif path_length == 4:
            return 0.35

        return round(max(0.1, 1.0 / (path_length + 1)), 4)


class ClinicalEvidenceScorer(BaseScorer):
    """Evaluates supporting clinical trial status and trial registry evidence."""

    def score(self, drug_node: Node, disease_node: Node, backend: GraphBackend) -> float:
        trials = backend.get_neighbors(drug_node.node_id, node_type="ClinicalTrial")
        if not trials:
            return 0.1  # Baseline exploratory clinical score

        score_val = 0.5
        for trial in trials:
            phase = str(trial.properties.get("phase", ""))
            if "Phase 3" in phase or "Phase 4" in phase:
                score_val = max(score_val, 0.95)
            elif "Phase 2" in phase:
                score_val = max(score_val, 0.80)
            elif "Phase 1" in phase:
                score_val = max(score_val, 0.65)

        return round(score_val, 4)


class PublicationScorer(BaseScorer):
    """Evaluates published PubMed literature citations and scientific bibliography."""

    def score(self, drug_node: Node, disease_node: Node, backend: GraphBackend) -> float:
        pubs = backend.get_neighbors(drug_node.node_id, node_type="Publication")
        if not pubs:
            return 0.2  # Baseline literature expectation score

        count = len(pubs)
        if count >= 3:
            return 0.95
        elif count == 2:
            return 0.85
        elif count == 1:
            return 0.70

        return 0.20


class ScorerEnsemble:
    """Configurable weighted ensemble of candidate disease evidence scorers."""

    def __init__(
        self,
        weights: Optional[Dict[str, float]] = None,
    ) -> None:
        self.weights = weights or {
            "target_overlap": 0.30,
            "pathway_overlap": 0.25,
            "graph_distance": 0.20,
            "clinical_evidence": 0.15,
            "publication_evidence": 0.10,
        }

        self.target_scorer = TargetOverlapScorer()
        self.pathway_scorer = PathwayOverlapScorer()
        self.distance_scorer = GraphDistanceScorer()
        self.clinical_scorer = ClinicalEvidenceScorer()
        self.pub_scorer = PublicationScorer()

    def evaluate(
        self, drug_node: Node, disease_node: Node, backend: GraphBackend
    ) -> ScoreBreakdown:
        """Compute individual component scores and weighted overall confidence/evidence."""
        s_target = self.target_scorer.score(drug_node, disease_node, backend)
        s_pathway = self.pathway_scorer.score(drug_node, disease_node, backend)
        s_dist = self.distance_scorer.score(drug_node, disease_node, backend)
        s_clinical = self.clinical_scorer.score(drug_node, disease_node, backend)
        s_pub = self.pub_scorer.score(drug_node, disease_node, backend)

        total_confidence = (
            self.weights["target_overlap"] * s_target
            + self.weights["pathway_overlap"] * s_pathway
            + self.weights["graph_distance"] * s_dist
            + self.weights["clinical_evidence"] * s_clinical
            + self.weights["publication_evidence"] * s_pub
        )
        total_confidence = min(1.0, max(0.0, total_confidence))

        # Evidence score combines mechanism target/pathway alignment with clinical & literature proof
        evidence_score = min(
            1.0,
            max(0.0, 0.40 * s_target + 0.30 * s_pathway + 0.15 * s_clinical + 0.15 * s_pub),
        )

        return ScoreBreakdown(
            target_overlap=round(s_target, 4),
            pathway_overlap=round(s_pathway, 4),
            graph_distance=round(s_dist, 4),
            clinical_evidence=round(s_clinical, 4),
            publication_evidence=round(s_pub, 4),
            total_confidence=round(total_confidence, 4),
            evidence_score=round(evidence_score, 4),
        )


def rank_candidate_diseases(
    drug_node_id: str,
    backend: GraphBackend,
    ensemble: Optional[ScorerEnsemble] = None,
    top_n: int = 5,
) -> List[Dict[str, Any]]:
    """
    Rank candidate diseases for drug repurposing based on multi-vector evidence.

    Args:
        drug_node_id: Unique drug node ID (e.g. 'DRUG:Aspirin').
        backend: GraphBackend instance.
        ensemble: Optional ScorerEnsemble instance.
        top_n: Number of top candidate indications to return.

    Returns:
        List of candidate disease dictionaries sorted by confidence score descending.
    """
    drug_node = backend.get_node(drug_node_id)
    if not drug_node:
        return []

    if ensemble is None:
        ensemble = ScorerEnsemble()

    diseases = backend.get_all_nodes(node_type="Disease")
    rankings: List[Dict[str, Any]] = []

    drug_targets = set(n.name for n in backend.get_neighbors(drug_node_id, node_type="Target"))
    drug_pathways: set[str] = set()
    for tnode in backend.get_neighbors(drug_node_id, node_type="Target"):
        for pnode in backend.get_neighbors(tnode.node_id, node_type="Pathway"):
            drug_pathways.add(pnode.name)

    for dis_node in diseases:
        score_bd = ensemble.evaluate(drug_node, dis_node, backend)

        dis_targets = set(
            n.name for n in backend.get_neighbors(dis_node.node_id, node_type="Target")
        )
        dis_pathways = set(
            n.name for n in backend.get_neighbors(dis_node.node_id, node_type="Pathway")
        )

        shared_targets = list(sorted(drug_targets.intersection(dis_targets)))
        shared_pathways = list(sorted(drug_pathways.intersection(dis_pathways)))

        # Direct targets from drug if shared is empty, or all disease targets
        supporting_targets = shared_targets if shared_targets else list(sorted(dis_targets))[:3]
        supporting_pathways = shared_pathways if shared_pathways else list(sorted(dis_pathways))[:3]

        rankings.append(
            {
                "name": dis_node.name,
                "ontology_id": dis_node.properties.get("ontology_id", "N/A"),
                "category": dis_node.properties.get("category", "General"),
                "confidence": score_bd.total_confidence,
                "evidence_score": score_bd.evidence_score,
                "targets": supporting_targets,
                "pathways": supporting_pathways,
                "score_breakdown": {
                    "target_overlap": score_bd.target_overlap,
                    "pathway_overlap": score_bd.pathway_overlap,
                    "graph_distance": score_bd.graph_distance,
                    "clinical_evidence": score_bd.clinical_evidence,
                    "publication_evidence": score_bd.publication_evidence,
                },
            }
        )

    # Sort descending by confidence score
    rankings.sort(key=lambda x: x["confidence"], reverse=True)
    return rankings[:top_n]

"""
Biological Pathway Database and Loader Abstractions.

Provides pathway definitions, target associations, and disease pathway maps
inspired by Reactome and KEGG pathway databases.
"""

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional


@dataclass
class PathwayRecord:
    """Standardized representation of a biological signaling pathway."""

    pathway_id: str
    name: str
    description: str = ""
    associated_targets: List[str] = field(default_factory=list)
    associated_diseases: List[str] = field(default_factory=list)


class PathwayDatabase:
    """In-memory curated Biological Pathway Database."""

    def __init__(self, records: Optional[List[PathwayRecord]] = None) -> None:
        self._pathways: Dict[str, PathwayRecord] = {}

        if records is None:
            records = self._get_default_records()

        for pathway in records:
            self.add_pathway(pathway)

    def add_pathway(self, pathway: PathwayRecord) -> None:
        """Add a pathway record to the database."""
        name_key = pathway.name.lower().strip()
        self._pathways[name_key] = pathway
        if pathway.pathway_id:
            self._pathways[pathway.pathway_id.lower().strip()] = pathway

    def get_pathway(self, query: str) -> Optional[PathwayRecord]:
        """Look up a pathway by name or pathway ID."""
        clean_query = query.strip().lower()
        return self._pathways.get(clean_query)

    def list_pathways(self) -> List[PathwayRecord]:
        """Return all unique pathway records in the database."""
        seen = set()
        unique_pathways = []
        for pathway in self._pathways.values():
            if pathway.name not in seen:
                seen.add(pathway.name)
                unique_pathways.append(pathway)
        return unique_pathways

    def to_dict(self) -> List[Dict[str, Any]]:
        """Return serialized list of all pathway records."""
        return [
            {
                "pathway_id": p.pathway_id,
                "name": p.name,
                "description": p.description,
                "associated_targets": p.associated_targets,
                "associated_diseases": p.associated_diseases,
            }
            for p in self.list_pathways()
        ]

    def _get_default_records(self) -> List[PathwayRecord]:
        """Provide curated seed dataset of biological signaling cascades."""
        return [
            PathwayRecord(
                pathway_id="PW:0000008",
                name="MAPK Signaling",
                description="Mitogen-activated protein kinase cascade regulating cell proliferation, differentiation, and survival.",
                associated_targets=["EGFR", "ERBB2", "RAF1", "BRAF", "KDR"],
                associated_diseases=[
                    "Non-Small Cell Lung Cancer",
                    "Colorectal Cancer",
                    "Breast Cancer",
                ],
            ),
            PathwayRecord(
                pathway_id="PW:0000009",
                name="PI3K-Akt Signaling",
                description="Phosphoinositide 3-kinase cascade promoting cellular growth, glucose metabolism, and survival.",
                associated_targets=["AKT1", "PIK3CA", "MTOR", "EGFR", "ERBB2"],
                associated_diseases=[
                    "Colorectal Cancer",
                    "Breast Cancer",
                    "Non-Small Cell Lung Cancer",
                ],
            ),
            PathwayRecord(
                pathway_id="PW:0000010",
                name="Inflammation",
                description="Pro-inflammatory mediator production and immune response regulation pathway.",
                associated_targets=["COX1", "COX2", "NFKB1", "TNF", "IL6", "NR3C1"],
                associated_diseases=[
                    "Colorectal Cancer",
                    "Rheumatoid Arthritis",
                    "Cardiovascular Disease",
                ],
            ),
            PathwayRecord(
                pathway_id="PW:0000011",
                name="AMPK Signaling",
                description="AMP-activated protein kinase energy sensing pathway controlling glucose and lipid homeostasis.",
                associated_targets=["PRKAA1", "PRKAA2", "ND1", "PPARA"],
                associated_diseases=["Type 2 Diabetes", "Metabolic Syndrome"],
            ),
            PathwayRecord(
                pathway_id="PW:0000012",
                name="VEGF Signaling",
                description="Vascular endothelial growth factor pathway mediating tumor angiogenesis and vascular permeability.",
                associated_targets=["KDR", "FLT4", "PDGFRB", "RAF1"],
                associated_diseases=[
                    "Renal Cell Carcinoma",
                    "Non-Small Cell Lung Cancer",
                    "Pulmonary Arterial Hypertension",
                ],
            ),
            PathwayRecord(
                pathway_id="PW:0000013",
                name="NF-kB Signaling",
                description="Nuclear factor kappa B transcription factor cascade governing cytokine production and immune cell activation.",
                associated_targets=["NFKB1", "TNF", "IL6", "NR3C1"],
                associated_diseases=["Rheumatoid Arthritis", "Colorectal Cancer"],
            ),
            PathwayRecord(
                pathway_id="PW:0000014",
                name="cGMP Signaling",
                description="Cyclic GMP second messenger pathway regulating vasodilation and smooth muscle relaxation.",
                associated_targets=["PDE5A", "PDE11A"],
                associated_diseases=["Erectile Dysfunction", "Pulmonary Arterial Hypertension"],
            ),
            PathwayRecord(
                pathway_id="PW:0000015",
                name="Lipid Metabolism",
                description="Cholesterol synthesis, fatty acid oxidation, and lipoprotein transport pathway.",
                associated_targets=["HMGCR", "PPARA"],
                associated_diseases=["Cardiovascular Disease", "Hypercholesterolemia"],
            ),
        ]


_GLOBAL_PATHWAY_DB: Optional[PathwayDatabase] = None


def get_pathway_db() -> PathwayDatabase:
    """Singleton getter for the global PathwayDatabase instance."""
    global _GLOBAL_PATHWAY_DB
    if _GLOBAL_PATHWAY_DB is None:
        _GLOBAL_PATHWAY_DB = PathwayDatabase()
    return _GLOBAL_PATHWAY_DB

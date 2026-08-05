"""
Curated Disease Database and Loader Abstractions.

Provides interfaces and implementations for Open Targets, DisGeNET, and an
in-memory curated disease database containing disease metadata, ontology IDs,
associated protein targets, known drugs, and affected pathways.
"""

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional


@dataclass
class DiseaseRecord:
    """Standardized representation of a biomedical disease entry."""

    name: str
    ontology_id: str
    category: str
    associated_proteins: List[str] = field(default_factory=list)
    known_drugs: List[str] = field(default_factory=list)
    affected_pathways: List[str] = field(default_factory=list)
    description: str = ""


class BaseDiseaseLoader(ABC):
    """Abstract base class for external disease database loaders."""

    @abstractmethod
    def load_diseases(self) -> Dict[str, DiseaseRecord]:
        """Load disease records indexed by disease name."""
        pass


class OpenTargetsLoader(BaseDiseaseLoader):
    """Interface loader for Open Targets Platform data."""

    def load_diseases(self) -> Dict[str, DiseaseRecord]:
        return {}


class DisGeNETLoader(BaseDiseaseLoader):
    """Interface loader for DisGeNET disease-gene association data."""

    def load_diseases(self) -> Dict[str, DiseaseRecord]:
        return {}


class DiseaseDatabase:
    """In-memory curated Disease Database storing disease metadata and target profiles."""

    def __init__(self, records: Optional[List[DiseaseRecord]] = None) -> None:
        self._diseases: Dict[str, DiseaseRecord] = {}

        if records is None:
            records = self._get_default_records()

        for disease in records:
            self.add_disease(disease)

    def add_disease(self, disease: DiseaseRecord) -> None:
        """Add a disease record to the database."""
        name_key = disease.name.lower().strip()
        self._diseases[name_key] = disease
        if disease.ontology_id:
            self._diseases[disease.ontology_id.lower().strip()] = disease

    def get_disease(self, query: str) -> Optional[DiseaseRecord]:
        """Look up a disease by name or ontology ID."""
        clean_query = query.strip().lower()
        return self._diseases.get(clean_query)

    def list_diseases(self) -> List[DiseaseRecord]:
        """Return all unique disease records in the database."""
        seen = set()
        unique_diseases = []
        for disease in self._diseases.values():
            if disease.name not in seen:
                seen.add(disease.name)
                unique_diseases.append(disease)
        return unique_diseases

    def to_dict(self) -> List[Dict[str, Any]]:
        """Return serialized list of all disease records."""
        return [
            {
                "name": d.name,
                "ontology_id": d.ontology_id,
                "category": d.category,
                "associated_proteins": d.associated_proteins,
                "known_drugs": d.known_drugs,
                "affected_pathways": d.affected_pathways,
                "description": d.description,
            }
            for d in self.list_diseases()
        ]

    def _get_default_records(self) -> List[DiseaseRecord]:
        """Provide curated seed dataset of clinically relevant diseases."""
        return [
            DiseaseRecord(
                name="Colorectal Cancer",
                ontology_id="MONDO:0005570",
                category="Oncology",
                associated_proteins=["COX1", "COX2", "EGFR", "VEGFR2", "KDR", "AKT1", "TP53"],
                known_drugs=["Celecoxib", "Fluorouracil", "Cetuximab"],
                affected_pathways=["Inflammation", "MAPK Signaling", "PI3K-Akt Signaling"],
                description="Malignant tumor of the large intestine associated with COX2 overexpression and EGFR signaling.",
            ),
            DiseaseRecord(
                name="Non-Small Cell Lung Cancer",
                ontology_id="EFO:0003060",
                category="Oncology",
                associated_proteins=["EGFR", "KDR", "ERBB2", "RAF1", "BRAF", "AKT1"],
                known_drugs=["Gefitinib", "Erlotinib", "Osimertinib"],
                affected_pathways=[
                    "MAPK Signaling",
                    "EGFR Signaling",
                    "PI3K-Akt Signaling",
                    "VEGF Signaling",
                ],
                description="Epithelial lung cancer driven by activating mutations in EGFR, KRAS, and receptor tyrosine kinases.",
            ),
            DiseaseRecord(
                name="Type 2 Diabetes",
                ontology_id="MONDO:0005148",
                category="Metabolic",
                associated_proteins=["PRKAA1", "PRKAA2", "PPARG", "INSR", "DPP4"],
                known_drugs=["Metformin", "Sitagliptin", "Pioglitazone"],
                affected_pathways=["AMPK Signaling", "Insulin Signaling", "Metabolic Regulation"],
                description="Metabolic disorder characterized by insulin resistance and hyperglycemia.",
            ),
            DiseaseRecord(
                name="Rheumatoid Arthritis",
                ontology_id="MONDO:0008383",
                category="Inflammation",
                associated_proteins=["TNF", "IL6", "NFKB1", "COX2", "JAK1", "JAK3"],
                known_drugs=["Dexamethasone", "Adalimumab", "Tofacitinib"],
                affected_pathways=["Inflammation", "NF-kB Signaling", "Cytokine Signaling"],
                description="Autoimmune inflammatory disease causing joint damage driven by TNF and interleukin signaling.",
            ),
            DiseaseRecord(
                name="Cardiovascular Disease",
                ontology_id="EFO:0000319",
                category="Cardiovascular",
                associated_proteins=["HMGCR", "ACE", "AGENT", "PPARA", "COX1"],
                known_drugs=["Atorvastatin", "Aspirin", "Enalapril"],
                affected_pathways=["Lipid Metabolism", "Inflammation", "RAAS Signaling"],
                description="Spectrum of disorders affecting the heart and blood vessels including coronary artery disease.",
            ),
            DiseaseRecord(
                name="Pulmonary Arterial Hypertension",
                ontology_id="MONDO:0005040",
                category="Cardiovascular",
                associated_proteins=["PDE5A", "EDN1", "KDR"],
                known_drugs=["Sildenafil", "Bosentan", "Ambrisentan"],
                affected_pathways=["cGMP Signaling", "Endothelin Pathway", "VEGF Signaling"],
                description="Progressive disease characterized by high blood pressure in pulmonary arteries.",
            ),
            DiseaseRecord(
                name="Breast Cancer",
                ontology_id="MONDO:0007254",
                category="Oncology",
                associated_proteins=["EGFR", "ERBB2", "ESR1", "PIK3CA", "AKT1"],
                known_drugs=["Lapatinib", "Trastuzumab", "Tamoxifen"],
                affected_pathways=[
                    "EGFR Signaling",
                    "PI3K-Akt Signaling",
                    "Estrogen Receptor Pathway",
                ],
                description="Heterogeneous breast malignancy driven by HER2 gene amplification or hormone receptor signaling.",
            ),
            DiseaseRecord(
                name="Renal Cell Carcinoma",
                ontology_id="MONDO:0005005",
                category="Oncology",
                associated_proteins=["KDR", "FLT4", "PDGFRB", "VHL", "MET"],
                known_drugs=["Sorafenib", "Sunitinib", "Pazopanib"],
                affected_pathways=["VEGF Signaling", "HIF-1 Signaling", "Angiogenesis"],
                description="Kidney adenocarcinoma characterized by hypervascularization and VHL tumor suppressor loss.",
            ),
            DiseaseRecord(
                name="Alzheimer's Disease",
                ontology_id="MONDO:0004975",
                category="Neurology",
                associated_proteins=["APP", "MAPT", "ACHE", "GSK3B", "BACE1"],
                known_drugs=["Donepezil", "Memantine"],
                affected_pathways=[
                    "Neuroinflammation",
                    "Amyloid Processing",
                    "Tau Phosphorylation",
                ],
                description="Neurodegenerative disease leading to cognitive decline, amyloid beta accumulation, and neurofibrillary tangles.",
            ),
        ]


_GLOBAL_DISEASE_DB: Optional[DiseaseDatabase] = None


def get_disease_db() -> DiseaseDatabase:
    """Singleton getter for the global DiseaseDatabase instance."""
    global _GLOBAL_DISEASE_DB
    if _GLOBAL_DISEASE_DB is None:
        _GLOBAL_DISEASE_DB = DiseaseDatabase()
    return _GLOBAL_DISEASE_DB

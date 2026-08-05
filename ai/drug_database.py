"""
Curated Drug Database and Modular Loader Abstractions.

Provides interfaces and implementations for DrugBank, ChEMBL, and an in-memory
curated drug repository containing drug metadata, SMILES, target profiles, ATC
classes, and known indications.
"""

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional


@dataclass
class DrugRecord:
    """Standardized representation of a biomedical drug entry."""

    name: str
    smiles: str
    mechanism: str
    approved: bool = True
    atc_class: str = "N/A"
    targets: List[str] = field(default_factory=list)
    indications: List[str] = field(default_factory=list)
    synonyms: List[str] = field(default_factory=list)
    chembl_id: Optional[str] = None
    drugbank_id: Optional[str] = None


class BaseDrugLoader(ABC):
    """Abstract base class for external drug database loaders."""

    @abstractmethod
    def load_drugs(self) -> Dict[str, DrugRecord]:
        """Load drug records indexed by drug name."""
        pass


class DrugBankLoader(BaseDrugLoader):
    """Interface loader for DrugBank database data."""

    def load_drugs(self) -> Dict[str, DrugRecord]:
        # Demo abstraction for DrugBank dataset loading
        return {}


class ChEMBLLoader(BaseDrugLoader):
    """Interface loader for ChEMBL database data."""

    def load_drugs(self) -> Dict[str, DrugRecord]:
        # Demo abstraction for ChEMBL dataset loading
        return {}


class DrugDatabase:
    """In-memory curated Drug Database storing comprehensive drug metadata."""

    def __init__(self, records: Optional[List[DrugRecord]] = None) -> None:
        self._drugs: Dict[str, DrugRecord] = {}
        self._smiles_map: Dict[str, DrugRecord] = {}

        if records is None:
            records = self._get_default_records()

        for drug in records:
            self.add_drug(drug)

    def add_drug(self, drug: DrugRecord) -> None:
        """Add a drug record to the database."""
        name_key = drug.name.lower().strip()
        self._drugs[name_key] = drug
        if drug.smiles:
            self._smiles_map[drug.smiles.strip()] = drug
        for syn in drug.synonyms:
            self._drugs[syn.lower().strip()] = drug

    def get_drug(self, query: str) -> Optional[DrugRecord]:
        """Look up a drug by name, synonym, or SMILES string."""
        clean_query = query.strip()
        name_key = clean_query.lower()
        if name_key in self._drugs:
            return self._drugs[name_key]
        if clean_query in self._smiles_map:
            return self._smiles_map[clean_query]
        return None

    def list_drugs(self) -> List[DrugRecord]:
        """Return all unique drug records in the database."""
        seen = set()
        unique_drugs = []
        for drug in self._drugs.values():
            if drug.name not in seen:
                seen.add(drug.name)
                unique_drugs.append(drug)
        return unique_drugs

    def to_dict(self) -> List[Dict[str, Any]]:
        """Return serialized list of all drug records."""
        return [
            {
                "name": d.name,
                "smiles": d.smiles,
                "mechanism": d.mechanism,
                "approved": d.approved,
                "atc_class": d.atc_class,
                "targets": d.targets,
                "indications": d.indications,
                "synonyms": d.synonyms,
                "chembl_id": d.chembl_id,
                "drugbank_id": d.drugbank_id,
            }
            for d in self.list_drugs()
        ]

    def _get_default_records(self) -> List[DrugRecord]:
        """Provide curated seed dataset of clinically relevant drugs."""
        return [
            DrugRecord(
                name="Aspirin",
                smiles="CC(=O)OC1=CC=CC=C1C(=O)O",
                mechanism="Irreversible COX-1 and COX-2 enzyme inhibitor, reducing prostaglandin synthesis.",
                approved=True,
                atc_class="N02BA01",
                targets=["COX1", "COX2", "NFKB1"],
                indications=["Inflammation", "Pain", "Cardiovascular Disease"],
                synonyms=["acetylsalicylic acid", "ASA"],
                chembl_id="CHEMBL25",
                drugbank_id="DB00945",
            ),
            DrugRecord(
                name="Metformin",
                smiles="CN(C)C(=N)N=C(N)N",
                mechanism="Activates AMP-activated protein kinase (AMPK) and inhibits mitochondrial Complex I.",
                approved=True,
                atc_class="A10BA02",
                targets=["PRKAA1", "PRKAA2", "ND1"],
                indications=["Type 2 Diabetes", "Metabolic Syndrome"],
                synonyms=["glucophage", "dimethylbiguanide"],
                chembl_id="CHEMBL1431",
                drugbank_id="DB00331",
            ),
            DrugRecord(
                name="Imatinib",
                smiles="CC1=C(C=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)NC4=NC=CC(=N4)C5=CN=CC=C5",
                mechanism="Potent inhibitor of BCR-ABL tyrosine kinase, KIT, and PDGFR.",
                approved=True,
                atc_class="L01EA01",
                targets=["ABL1", "KIT", "PDGFRB", "PDGFRA"],
                indications=["Chronic Myeloid Leukemia", "Gastrointestinal Stromal Tumor"],
                synonyms=["gleevec", "STI571"],
                chembl_id="CHEMBL941",
                drugbank_id="DB00619",
            ),
            DrugRecord(
                name="Atorvastatin",
                smiles="CC(C)C1=C(C(=C(N1CCC(CC(CC(=O)O)O)O)C2=CC=C(C=C2)F)C3=CC=CC=C3)C(=O)NC4=CC=CC=C4",
                mechanism="Competitive inhibitor of HMG-CoA reductase (HMGCR).",
                approved=True,
                atc_class="C10AA05",
                targets=["HMGCR", "PPARA"],
                indications=["Hypercholesterolemia", "Cardiovascular Disease"],
                synonyms=["lipitor"],
                chembl_id="CHEMBL1487",
                drugbank_id="DB01076",
            ),
            DrugRecord(
                name="Dexamethasone",
                smiles="CC1CC2C3CCC4=CC(=O)C=CC4(C3(C(CC2(C1(C(=O)CO)O)C)O)F)C",
                mechanism="Glucocorticoid receptor agonist suppressing inflammatory signaling pathways.",
                approved=True,
                atc_class="H02AB02",
                targets=["NR3C1", "NFKB1", "TNF"],
                indications=["Rheumatoid Arthritis", "Inflammation", "COVID-19"],
                synonyms=["decadron"],
                chembl_id="CHEMBL384467",
                drugbank_id="DB01234",
            ),
            DrugRecord(
                name="Sildenafil",
                smiles="CCCC1=NC(=C2C(=O)NC(=NC2=N1)C3=C(C=CC(=C3)S(=O)(=O)N4CCN(CC4)C)OCC)C",
                mechanism="Selective phosphodiesterase type 5 (PDE5) inhibitor.",
                approved=True,
                atc_class="G04BE03",
                targets=["PDE5A", "PDE11A"],
                indications=["Erectile Dysfunction", "Pulmonary Arterial Hypertension"],
                synonyms=["viagra", "revatio"],
                chembl_id="CHEMBL192",
                drugbank_id="DB00203",
            ),
            DrugRecord(
                name="Lapatinib",
                smiles="CS(=O)(=O)CCNCC1=CC=C(O1)C2=CC3=C(C=C2)N=CN=C3NC4=CC(=C(C=C4)OCC5=CC(=CC=C5)F)Cl",
                mechanism="Dual EGFR and HER2 (ERBB2) tyrosine kinase inhibitor.",
                approved=True,
                atc_class="L01EH01",
                targets=["EGFR", "ERBB2"],
                indications=["Breast Cancer", "Non-Small Cell Lung Cancer"],
                synonyms=["tykerb"],
                chembl_id="CHEMBL554",
                drugbank_id="DB01259",
            ),
            DrugRecord(
                name="Sorafenib",
                smiles="CNC(=O)C1=NC=CC(=C1)OC2=CC=C(C=C2)NC(=O)NC3=CC(=C(C=C3)Cl)C(F)(F)F",
                mechanism="Multi-kinase inhibitor targeting VEGFR2, VEGFR3, PDGFRB, and RAF kinases.",
                approved=True,
                atc_class="L01EX02",
                targets=["KDR", "FLT4", "PDGFRB", "RAF1", "BRAF"],
                indications=["Renal Cell Carcinoma", "Hepatocellular Carcinoma"],
                synonyms=["nexavar"],
                chembl_id="CHEMBL1336",
                drugbank_id="DB00398",
            ),
        ]


_GLOBAL_DRUG_DB: Optional[DrugDatabase] = None


def get_drug_db() -> DrugDatabase:
    """Singleton getter for the global DrugDatabase instance."""
    global _GLOBAL_DRUG_DB
    if _GLOBAL_DRUG_DB is None:
        _GLOBAL_DRUG_DB = DrugDatabase()
    return _GLOBAL_DRUG_DB

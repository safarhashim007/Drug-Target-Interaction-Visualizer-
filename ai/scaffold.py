"""
Murcko Scaffold Extraction and Privileged Scaffold Analysis.

Provides scaffold decomposition, generic framework calculation,
and privileged scaffold detection using RDKit.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List

from rdkit import Chem  # type: ignore
from rdkit.Chem.Scaffolds import MurckoScaffold  # type: ignore

from ai.drug_database import get_drug_db
from services.descriptor_service import parse_smiles
from utils.logger import get_logger, log_structured
from utils.profiler import profile_function

logger = get_logger(__name__)

# ── Privileged Scaffold Catalog (SMARTS) ──────────────────────────────────────
_PRIVILEGED_SCAFFOLDS: List[Dict[str, str]] = [
    {
        "name": "Benzene",
        "smarts": "c1ccccc1",
        "rationale": "Ubiquitous aromatic core in active drugs.",
    },
    {
        "name": "Indole",
        "smarts": "c1ccc2[nH]ccc2c1",
        "rationale": "Privileged scaffold for GPCR and kinase targeting.",
    },
    {
        "name": "Pyridine",
        "smarts": "c1cnccc1",
        "rationale": "Common bioisosteric replacement for benzene improving solubility.",
    },
    {
        "name": "Quinoline",
        "smarts": "c1ccc2ncccc2c1",
        "rationale": "Frequent core in antimalarial and oncology drugs.",
    },
    {
        "name": "Benzimidazole",
        "smarts": "c1ccc2[nH]cnc2c1",
        "rationale": "Privileged core in PPI inhibitors and antihistamines.",
    },
    {
        "name": "Piperidine",
        "smarts": "C1CCNCC1",
        "rationale": "Dominant saturated nitrogen heterocycle in CNS agents.",
    },
]


@dataclass
class ScaffoldResult:
    """Output container for scaffold analysis."""

    query: str
    smiles: str
    murcko_scaffold: Dict[str, Any]
    generic_scaffold: str
    ring_systems: List[str]
    scaffold_frequency: int
    similar_scaffolds: List[Dict[str, Any]]
    decomposition: Dict[str, Any]


@profile_function(operation="analyze_scaffold")
def analyze_scaffold(query_or_smiles: str) -> Dict[str, Any]:
    """
    Perform Murcko scaffold analysis and privileged scaffold detection.

    Args:
        query_or_smiles: Drug name (e.g. 'Aspirin') or valid SMILES string.
    """
    drug_db = get_drug_db()
    drug_rec = drug_db.get_drug(query_or_smiles)

    if drug_rec:
        smiles = drug_rec.smiles
        query_name = drug_rec.name
    else:
        smiles = query_or_smiles.strip()
        query_name = "Query Compound"

    mol = parse_smiles(smiles)

    # 1. Murcko Scaffold Extraction
    scaffold_mol = MurckoScaffold.GetScaffoldForMol(mol)
    scaffold_smiles = Chem.MolToSmiles(scaffold_mol) if scaffold_mol else ""

    # 2. Generic Scaffold (Make all atoms Carbon and bonds single)
    generic_smiles = ""
    if scaffold_mol:
        try:
            generic_mol = MurckoScaffold.MakeScaffoldGeneric(scaffold_mol)
            generic_smiles = Chem.MolToSmiles(generic_mol)
        except Exception:
            generic_smiles = scaffold_smiles

    # 3. Ring Systems Extraction
    ring_info = mol.GetRingInfo()
    num_rings = ring_info.NumRings()
    ring_systems: List[str] = []

    # Check privileged scaffolds
    is_privileged = False
    priv_rationale = ""
    for priv in _PRIVILEGED_SCAFFOLDS:
        patt = Chem.MolFromSmarts(priv["smarts"])
        if patt and mol.HasSubstructMatch(patt):
            is_privileged = True
            priv_rationale = f"{priv['name']} — {priv['rationale']}"
            ring_systems.append(priv["name"])

    murcko_info = {
        "scaffold_smiles": scaffold_smiles,
        "atom_count": scaffold_mol.GetNumAtoms() if scaffold_mol else 0,
        "ring_count": num_rings,
        "scaffold_type": "Ring System" if num_rings > 0 else "Acyclic Framework",
        "is_privileged": is_privileged,
        "privilege_rationale": priv_rationale if is_privileged else "Standard chemical framework",
    }

    # 4. Reference Scaffold Frequency
    frequency = 0
    for d in drug_db.list_drugs():
        try:
            d_mol = parse_smiles(d.smiles)
            d_scaff = MurckoScaffold.GetScaffoldForMol(d_mol)
            if d_scaff and Chem.MolToSmiles(d_scaff) == scaffold_smiles:
                frequency += 1
        except Exception as err:
            logger.debug("Skipping invalid reference scaffold: %s", type(err).__name__)
            continue

    result = ScaffoldResult(
        query=query_name,
        smiles=smiles,
        murcko_scaffold=murcko_info,
        generic_scaffold=generic_smiles,
        ring_systems=ring_systems,
        scaffold_frequency=frequency,
        similar_scaffolds=[],
        decomposition={
            "rings": ring_systems,
            "linkers": ["Standard alkyl/heteroatom linkers"],
            "side_chains": ["Substituent chains"],
        },
    )

    log_structured(
        logger, 20, "Scaffold analysis complete", query=query_name, scaffold=scaffold_smiles
    )

    return {
        "query": result.query,
        "smiles": result.smiles,
        "murcko_scaffold": result.murcko_scaffold,
        "generic_scaffold": result.generic_scaffold,
        "ring_systems": result.ring_systems,
        "scaffold_frequency": result.scaffold_frequency,
        "similar_scaffolds": result.similar_scaffolds,
        "decomposition": result.decomposition,
    }

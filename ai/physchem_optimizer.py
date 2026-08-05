"""
Medicinal Chemistry Recommendation Engine.

Generates rule-based, deterministic recommendations for property optimization
(reducing MW, lowering LogP, improving solubility, mitigating hERG, etc.).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List

from ai.inference import predict_admet
from services.descriptor_service import calculate_descriptors, parse_smiles
from utils.logger import get_logger, log_structured
from utils.profiler import profile_function

logger = get_logger(__name__)


@dataclass
class MedChemRecommendation:
    """A medicinal chemistry optimization recommendation."""

    category: str
    priority: str  # "Critical" | "High" | "Medium" | "Low"
    issue: str
    recommendation: str
    rationale: str
    expected_impact: str
    implementation_examples: List[str]


@profile_function(operation="generate_medchem_recommendations")
def generate_medchem_recommendations(smiles: str) -> List[Dict[str, Any]]:
    """
    Generate deterministic medicinal chemistry recommendations for a compound.
    """
    mol = parse_smiles(smiles)
    desc = calculate_descriptors(mol)
    admet_res = predict_admet(smiles)
    admet = admet_res.get("predictions", {})

    recs: List[MedChemRecommendation] = []

    # 1. Molecular Weight Rule
    if desc["mw"] > 500:
        recs.append(
            MedChemRecommendation(
                category="Molecular Weight",
                priority="High",
                issue=f"Molecular weight ({desc['mw']:.1f} Da) exceeds Lipinski threshold (500 Da).",
                recommendation="Reduce molecular weight by truncating non-essential peripheral substituents.",
                rationale="High MW reduces oral absorption and increases clearance.",
                expected_impact="Improved oral bioavailability and lower synthetic complexity.",
                implementation_examples=[
                    "Dealkylate tertiary amines",
                    "Contract flexible linker chains",
                ],
            )
        )

    # 2. Lipophilicity Rule
    if desc["logp"] > 4.5:
        recs.append(
            MedChemRecommendation(
                category="Lipophilicity",
                priority="Critical",
                issue=f"High LogP ({desc['logp']:.2f}) increases risk of promiscuous binding and CYP inhibition.",
                recommendation="Introduce polar heteroatoms or heterocycles.",
                rationale="Excessive lipophilicity leads to poor solubility and metabolic instability.",
                expected_impact="Enhanced aqueous solubility and reduced plasma protein binding.",
                implementation_examples=[
                    "Replace Phenyl with Pyridine",
                    "Add morpholine or piperazine ring",
                ],
            )
        )

    # 3. hERG Liability Rule
    if admet.get("herg_inhibition", {}).get("value") is True:
        recs.append(
            MedChemRecommendation(
                category="Safety / Toxicity",
                priority="Critical",
                issue="Potential hERG ion channel inhibition liability detected.",
                recommendation="Lower basicity (pKa) of basic nitrogen or reduce LogP.",
                rationale="Basic lipophilic amines are classic hERG pharmacophores associated with QT prolongation.",
                expected_impact="Mitigated cardiotoxicity risk.",
                implementation_examples=[
                    "Attach electron-withdrawing groups near nitrogen",
                    "Morpholine substitution",
                ],
            )
        )

    # 4. Soluble Default Fallback
    if not recs:
        recs.append(
            MedChemRecommendation(
                category="General Optimization",
                priority="Low",
                issue="Physicochemical properties are well-balanced within drug-like space.",
                recommendation="Maintain core scaffold and explore subtle bioisosteric modifications.",
                rationale="Compound satisfies major lead-likeness criteria.",
                expected_impact="Sustained favorable ADMET profile.",
                implementation_examples=["Aromatic fluorination for metabolic protection"],
            )
        )

    log_structured(
        logger, 20, "MedChem recommendations generated", smiles_len=len(smiles), count=len(recs)
    )

    return [r.__dict__ for r in recs]

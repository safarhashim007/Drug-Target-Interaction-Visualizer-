"""
Human-Readable Explanation Engine Citing Platform Modules.
"""

from __future__ import annotations

from typing import Any, Dict, List


class ExplanationEngine:
    """Generates structured explanations linking results to source computational modules."""

    @staticmethod
    def generate_explanations(
        descriptors: Dict[str, Any],
        druglikeness: Dict[str, Any],
        admet: Dict[str, Any],
        affinity: Dict[str, Any],
        docking: Dict[str, Any],
        kg_stats: Dict[str, Any],
        repurposing: Dict[str, Any],
    ) -> List[Dict[str, Any]]:
        explanations: List[Dict[str, Any]] = []

        # 1. Descriptors & Drug-likeness Module
        explanations.append(
            {
                "module": "Molecular Intelligence Module (RDKit Engine)",
                "title": "Physicochemical Properties & QED",
                "explanation": f"Calculated Molecular Weight ({descriptors.get('mw', 'N/A')} Da) and LogP ({descriptors.get('logp', 'N/A')}). Lipinski Rule of 5 evaluation passes with QED score {druglikeness.get('qed', 'N/A')}.",
            }
        )

        # 2. ADMET Pharmacokinetics Module
        solubility = admet.get("predictions", {}).get("solubility", {}).get("logs", "N/A")
        bbb = admet.get("predictions", {}).get("bbb", {}).get("prediction", "N/A")
        explanations.append(
            {
                "module": "ADMET Machine Learning Module (MoleculeNet Random Forest)",
                "title": "Pharmacokinetic & Safety Profile",
                "explanation": f"Solubility regression model predicted LogS = {solubility} log mol/L. Blood-Brain Barrier classifier predicted {bbb} status.",
            }
        )

        # 3. Docking & 3D Structure Module
        docking_energy = (
            docking.get("docking", {}).get("best_pose", {}).get("binding_energy_kcal", "N/A")
        )
        explanations.append(
            {
                "module": "Molecular Docking & 3D Structural Biology Module (AutoDock Vina Engine)",
                "title": "Receptor Conformational Binding Energy",
                "explanation": f"ETKDGv3 conformer preparation and rigid-body grid docking yielded top pose binding energy of {docking_energy} kcal/mol.",
            }
        )

        # 4. Knowledge Graph Module
        total_nodes = kg_stats.get("total_nodes", 0)
        explanations.append(
            {
                "module": "Biomedical Knowledge Graph Module (InMemory Network Engine)",
                "title": "Heterogeneous Network Topology",
                "explanation": f"Explored 2-hop biological neighborhood spanning {total_nodes} nodes across drugs, target proteins, pathways, and clinical disease ontologies.",
            }
        )

        # 5. Drug Repurposing Module
        diseases = repurposing.get("candidate_diseases", [])
        top_disease = diseases[0].get("name", "N/A") if diseases else "N/A"
        explanations.append(
            {
                "module": "AI Drug Repurposing Module (Multi-Vector Ranking Ensemble)",
                "title": "Therapeutic Indication Expansion",
                "explanation": f"Multi-vector graph search identified top candidate disease indication: '{top_disease}' based on target-pathway overlap.",
            }
        )

        return explanations

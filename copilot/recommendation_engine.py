"""
Deterministic AI Recommendation Engine for Computational Drug Discovery.
"""

from __future__ import annotations

from typing import Any, Dict, List


class RecommendationEngine:
    """Generates rule-based, deterministic recommendations from workflow outputs."""

    @staticmethod
    def generate_recommendations(
        descriptors: Dict[str, Any],
        druglikeness: Dict[str, Any],
        admet: Dict[str, Any],
        docking: Dict[str, Any],
        affinity: Dict[str, Any],
        screening: Dict[str, Any],
        lead_opt: Dict[str, Any],
    ) -> List[Dict[str, Any]]:
        recs: List[Dict[str, Any]] = []

        # 1. Docking vs BBB Permeability Check
        binding_energy = (
            docking.get("docking", {}).get("best_pose", {}).get("binding_energy_kcal", 0.0)
        )
        bbb_pred = admet.get("predictions", {}).get("bbb", {}).get("prediction", "BBB-")

        if binding_energy <= -7.0 and bbb_pred == "BBB-":
            recs.append(
                {
                    "category": "Pharmacokinetics & Target Binding",
                    "priority": "HIGH",
                    "recommendation": "Favorable Binding Energy but Low BBB Permeability",
                    "details": f"This molecule demonstrates favorable docking energy ({binding_energy} kcal/mol) but poor blood-brain barrier permeability (BBB-). Consider adjusting lipophilicity (LogP) or reducing polar surface area (TPSA).",
                    "action": "Optimize TPSA & LogP",
                }
            )

        # 2. Ames Toxicity Alert
        ames_pred = admet.get("predictions", {}).get("ames", {}).get("prediction", "Non-toxic")
        if ames_pred == "Toxic":
            recs.append(
                {
                    "category": "Safety Alert",
                    "priority": "CRITICAL",
                    "recommendation": "Potential Mutagenicity Structural Alert",
                    "details": "Ames mutagenicity model flagged potential toxicity. Recommend bioisosteric replacement of reactive aromatic amine or nitro functional groups.",
                    "action": "Recommend Bioisosteric Replacement",
                }
            )

        # 3. Scaffold Optimization
        qed = druglikeness.get("qed", 0.5)
        if qed < 0.6:
            recs.append(
                {
                    "category": "Medicinal Chemistry",
                    "priority": "MEDIUM",
                    "recommendation": "Low Quantitative Estimate of Drug-Likeness (QED)",
                    "details": f"QED score is {qed:.2f}. Recommend scaffold optimization to improve synthetic accessibility and Reduce rotatable bond count.",
                    "action": "Recommend Scaffold Optimization",
                }
            )

        # 4. Off-Target Liability Detection
        hits = screening.get("top_targets", [])
        high_affinity_hits = [h for h in hits if h.get("affinity", 0.0) >= 7.5]
        if len(high_affinity_hits) >= 3:
            recs.append(
                {
                    "category": "Polypharmacology",
                    "priority": "HIGH",
                    "recommendation": "Potential Off-Target Liabilities Detected",
                    "details": f"Virtual screening identified {len(high_affinity_hits)} targets with high predicted affinity (pKd >= 7.5). Compare against known kinase/GPCR inhibitor panels to avoid off-target side effects.",
                    "action": "Compare against known kinase inhibitors",
                }
            )

        # 5. Molecular Dynamics Stability Recommendation
        if binding_energy <= -8.0:
            recs.append(
                {
                    "category": "Dynamics & Stability",
                    "priority": "MEDIUM",
                    "recommendation": "High Affinity Binding Pocket Candidate",
                    "details": f"Strong predicted binding affinity ({binding_energy} kcal/mol). Run 50ns explicit-solvent Molecular Dynamics simulation to evaluate binding pocket conformational stability and RMSD fluctuations.",
                    "action": "Run Molecular Dynamics",
                }
            )

        # Fallback general recommendation if empty
        if not recs:
            recs.append(
                {
                    "category": "Lead Optimization",
                    "priority": "LOW",
                    "recommendation": "Balanced Drug Candidate Profile",
                    "details": "Candidate demonstrates balanced physicochemical and pharmacokinetic properties. Proceed with in vitro binding validation assays.",
                    "action": "Proceed to In Vitro Testing",
                }
            )

        return recs

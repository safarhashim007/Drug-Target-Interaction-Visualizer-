"""
Molecule Comparison Engine.

Performs side-by-side comparison of SMILES strings, descriptors, and ADMET profiles.
"""

from __future__ import annotations

from typing import Any, Dict, List

from ai.inference import predict_admet
from services.descriptor_service import calculate_descriptors, parse_smiles


class MoleculeComparisonEngine:
    """Side-by-side multi-molecule property comparison solver."""

    @staticmethod
    def compare_molecules(smiles_list: List[str]) -> Dict[str, Any]:
        """Compare multiple SMILES strings across descriptors and ADMET predictions."""
        comparison_results = []

        for smiles in smiles_list:
            mol = parse_smiles(smiles)
            if not mol:
                continue

            desc = calculate_descriptors(mol)
            admet = predict_admet(smiles)

            comparison_results.append(
                {
                    "smiles": smiles,
                    "mw": desc["mw"],
                    "logp": desc["logp"],
                    "tpsa": desc["tpsa"],
                    "hbd": desc["hbd"],
                    "hba": desc["hba"],
                    "solubility_logs": admet["predictions"]["solubility"].get("logs", -2.0),
                    "bbb_prediction": admet["predictions"]["bbb"].get("prediction", "BBB-"),
                    "ames_prediction": admet["predictions"]["ames"].get("prediction", "Non-toxic"),
                }
            )

        return {
            "compounds": comparison_results,
            "total_compared": len(comparison_results),
        }

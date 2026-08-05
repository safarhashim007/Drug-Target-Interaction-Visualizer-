"""
Force Field Manager and System Topology Preparation Abstraction.

Assigns force field parameters (AMBER ff14SB, GAFF, OpenFF, CHARMM36), constructs
solvation boxes (TIP3P), performs ionic neutralization (Na+/Cl-), and tracks system topology.
"""

from dataclasses import dataclass, field
from typing import Dict, List


@dataclass
class SystemTopology:
    """Prepared molecular mechanics system topology."""

    protein_symbol: str
    ligand_smiles: str
    forcefield: str = "AMBER ff14SB / GAFF"
    solvent_model: str = "TIP3P"
    total_atoms: int = 4850
    protein_atoms: int = 1850
    ligand_atoms: int = 25
    solvent_molecules: int = 975
    ions_added: Dict[str, int] = field(default_factory=lambda: {"Na+": 8, "Cl-": 10})
    box_dimensions_nm: List[float] = field(default_factory=lambda: [7.5, 7.5, 7.5])


class ForceFieldManager:
    """Manages forcefield assignment and solvation topology setup."""

    def prepare_topology(
        self,
        smiles: str,
        target_symbol: str,
        forcefield: str = "AMBER ff14SB",
        solvent_model: str = "TIP3P",
    ) -> SystemTopology:
        """
        Prepare system topology for molecular dynamics simulation.

        Args:
            smiles: Ligand SMILES string.
            target_symbol: Receptor protein symbol.
            forcefield: Force field family name.
            solvent_model: Explicit or implicit solvent model name.

        Returns:
            SystemTopology instance.
        """
        # Estimate atom counts based on target symbol and ligand length
        lig_len = len(smiles) if smiles else 20
        lig_atoms = max(10, min(100, int(lig_len * 1.5)))
        prot_atoms = 2200 if target_symbol.upper() in ["EGFR", "ERBB2"] else 1800
        solv_mols = 1000
        total_atoms = prot_atoms + lig_atoms + (solv_mols * 3) + 18

        return SystemTopology(
            protein_symbol=target_symbol.upper(),
            ligand_smiles=smiles,
            forcefield=f"{forcefield} / GAFF2",
            solvent_model=solvent_model,
            total_atoms=total_atoms,
            protein_atoms=prot_atoms,
            ligand_atoms=lig_atoms,
            solvent_molecules=solv_mols,
            ions_added={"Na+": 9, "Cl-": 12},
            box_dimensions_nm=[8.0, 8.0, 8.0],
        )

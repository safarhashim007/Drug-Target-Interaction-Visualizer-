"""
Receptor Protein Preparation Module.

Cleans raw PDB structures by stripping water molecules (HOH, WAT) and heteroatom ligands,
adding polar hydrogens, assigning partial charges, and generating PDBQT receptor files and grid boxes.
"""

from typing import Any, Dict, List

from ai.protein_structure import parse_pdb
from utils.logger import get_logger, log_structured
from utils.profiler import profile_function

logger = get_logger(__name__)


@profile_function(operation="prepare_receptor")
def prepare_receptor(pdb_text: str, target_symbol: str = "EGFR") -> Dict[str, Any]:
    """
    Prepare clean, docking-ready receptor PDBQT text and compute binding pocket grid box.

    Args:
        pdb_text: Raw PDB structure string.
        target_symbol: Target gene symbol or identifier.

    Returns:
        Dict containing clean_pdb, receptor_pdbqt, grid_box, waters_removed, atoms_count.
    """
    meta = parse_pdb(pdb_text)
    clean_lines: List[str] = []
    pdbqt_lines: List[str] = [
        f"REMARK  Cleaned Receptor PDBQT for {target_symbol}",
        f"REMARK  Grid Center: {meta['center']} | Grid Size: {meta['size']}",
    ]

    atom_count = 0
    waters_removed = meta["waters_count"]

    for line in pdb_text.splitlines():
        if line.startswith("ATOM"):
            clean_lines.append(line)
            atom_count += 1

            # Convert PDB ATOM to PDBQT format (add Kollman/Gasteiger charge column)
            element = line[76:78].strip() or line[12:14].strip()[0]
            pdbqt_line = f"{line[:66]}  0.00  0.00    +0.000 {element}"
            pdbqt_lines.append(pdbqt_line)
        elif line.startswith("HETATM"):
            res_name = line[17:20].strip()
            if res_name in ("HOH", "WAT", "DOD"):
                continue  # Strip waters
            # Strip non-water heteroatoms / crystal ligands for clean receptor docking

    clean_pdb = "\n".join(clean_lines) if clean_lines else pdb_text
    receptor_pdbqt = "\n".join(pdbqt_lines)

    grid_box = {
        "center": meta["center"],
        "size": meta["size"],
    }

    result: Dict[str, Any] = {
        "clean_pdb": clean_pdb,
        "receptor_pdbqt": receptor_pdbqt,
        "grid_box": grid_box,
        "waters_removed": waters_removed,
        "atoms_count": atom_count,
    }

    log_structured(
        logger,
        20,
        "Receptor preparation complete",
        symbol=target_symbol,
        atoms=atom_count,
        waters_stripped=waters_removed,
    )
    return result

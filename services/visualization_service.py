"""
Molecular visualization service.

Generates 2D SVG structural drawings and 3D MolBlock coordinate
representations from RDKit Mol objects.
"""

from typing import Any, Optional

from rdkit import Chem  # type: ignore
from rdkit.Chem import AllChem  # type: ignore
from rdkit.Chem.Draw import rdMolDraw2D  # type: ignore

from config import Config
from utils.exceptions import VisualizationError
from utils.logger import get_logger, log_structured
from utils.profiler import profile_function

logger = get_logger(__name__)


@profile_function(operation="generate_2d_svg")
def generate_2d_svg(mol: Any) -> str:
    """
    Render a 2D SVG vector image of the molecule.

    Uses RDKit's MolDraw2DSVG to produce an inline SVG string with
    stereo annotations and transparent background.

    Args:
        mol: RDKit Mol object.

    Returns:
        SVG markup string.

    Raises:
        VisualizationError: If SVG generation fails.
    """
    try:
        drawer = rdMolDraw2D.MolDraw2DSVG(Config.SVG_WIDTH, Config.SVG_HEIGHT)
        opts = drawer.drawOptions()
        opts.addStereoAnnotation = True  # type: ignore
        opts.clearBackground = False  # type: ignore
        opts.padding = 0.05  # type: ignore
        opts.bondLineWidth = 2.0  # type: ignore
        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()
        svg: str = drawer.GetDrawingText()
        log_structured(logger, 10, "Generated 2D SVG vector markup", length_bytes=len(svg))
        return svg
    except Exception as e:
        log_structured(logger, 40, "2D SVG generation failed", error=str(e))
        raise VisualizationError(f"2D SVG generation failed: {e}") from e


@profile_function(operation="generate_3d_molblock")
def generate_3d_molblock(mol: Any) -> Optional[str]:
    """
    Generate a 3D MolBlock with MMFF force-field optimized coordinates.

    Process:
        1. Add explicit hydrogens
        2. Embed 3D coordinates via distance geometry
        3. Optimize with MMFF (Merck Molecular Force Field)
        4. Convert to V2000 MolBlock text

    Args:
        mol: RDKit Mol object.

    Returns:
        V2000 MolBlock string, or None if 3D embedding fails.
    """
    try:
        mol_3d = Chem.AddHs(mol)
        embed_result: int = AllChem.EmbedMolecule(  # type: ignore
            mol_3d, randomSeed=Config.EMBED_RANDOM_SEED
        )

        if embed_result == -1:
            log_structured(logger, 30, "3D embedding failed due to complexity")
            return None

        try:
            AllChem.MMFFOptimizeMolecule(mol_3d)  # type: ignore
        except Exception as e:
            log_structured(logger, 10, "MMFF optimization non-critical fallback", error=str(e))

        molblock: str = Chem.MolToMolBlock(mol_3d)
        log_structured(logger, 10, "Generated 3D MolBlock coordinates", length_bytes=len(molblock))
        return molblock
    except Exception as e:
        log_structured(logger, 30, "3D MolBlock generation failed", error=str(e))
        return None

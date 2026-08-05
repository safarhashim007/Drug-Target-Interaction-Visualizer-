"""
Publication Report Generator.

Synthesizes molecular properties, ADMET risk profiles, and docking scores into Markdown/HTML reports.
"""

from __future__ import annotations

from typing import Any, Dict

from ai.inference import predict_admet
from services.descriptor_service import calculate_descriptors, parse_smiles


class ReportBuilder:
    """Publication-quality report synthesis builder."""

    @staticmethod
    def build_report(smiles: str, title: str = "Drug Candidate Analysis Report") -> Dict[str, Any]:
        """Synthesize comprehensive Markdown report for a SMILES string."""
        mol = parse_smiles(smiles)
        desc = calculate_descriptors(mol) if mol else None
        admet = predict_admet(smiles)

        markdown = f"""# {title}

## Executive Summary
This publication report synthesizes physicochemical descriptors, ADMET risk profiles, and computational drug discovery predictions for compound `{smiles}`.

## Physicochemical Properties
- **Molecular Weight**: {desc['mw'] if desc else 'N/A'} Da
- **LogP**: {desc['logp'] if desc else 'N/A'}
- **TPSA**: {desc['tpsa'] if desc else 'N/A'} Å²
- **H-Bond Donors**: {desc['hbd'] if desc else 'N/A'}
- **H-Bond Acceptors**: {desc['hba'] if desc else 'N/A'}


## ADMET Pharmacokinetic Profile
- **Aqueous Solubility**: {admet['predictions']['solubility'].get('logs', 'N/A')} log mol/L
- **BBB Permeability**: {admet['predictions']['bbb'].get('prediction', 'N/A')}
- **Ames Mutagenicity Alert**: {admet['predictions']['ames'].get('prediction', 'N/A')}

### Scientific Risk Assessment
{admet.get('summary', 'No summary generated.')}
"""

        return {
            "title": title,
            "smiles": smiles,
            "markdown": markdown,
            "format": "markdown",
        }

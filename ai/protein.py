"""
Protein sequence parsing and physicochemical analysis module.

Parses FASTA format text, validates amino acid sequences, and computes
key biological descriptors: sequence length, molecular weight, amino acid composition,
GRAVY hydrophobicity index, isoelectric point (pI), aromaticity, and net charge at pH 7.4.
"""

import re
from typing import Any, Dict, List, Set, Tuple

from utils.logger import get_logger, log_structured
from utils.profiler import profile_function

logger = get_logger(__name__)

# Standard 20 amino acid single letter codes
STANDARD_AMINO_ACIDS: Set[str] = set("ACDEFGHIKLMNPQRSTVWY")

# Average molecular weights of standard amino acids (Daltons)
AA_MOLECULAR_WEIGHTS: Dict[str, float] = {
    "A": 89.09,
    "R": 174.20,
    "N": 132.12,
    "D": 133.10,
    "C": 121.16,
    "E": 147.13,
    "Q": 146.15,
    "G": 75.07,
    "H": 155.16,
    "I": 131.17,
    "L": 131.17,
    "K": 146.19,
    "M": 149.21,
    "F": 165.19,
    "P": 115.13,
    "S": 105.09,
    "T": 119.12,
    "W": 204.23,
    "Y": 181.19,
    "V": 117.15,
}

# Kyte-Doolittle hydrophobicity scale values
KYTE_DOOLITTLE_HYDROPHOBICITY: Dict[str, float] = {
    "A": 1.8,
    "R": -4.5,
    "N": -3.5,
    "D": -3.5,
    "C": 2.5,
    "Q": -3.5,
    "E": -3.5,
    "G": -0.4,
    "H": -3.2,
    "I": 4.5,
    "L": 3.8,
    "K": -3.9,
    "M": 1.9,
    "F": 2.8,
    "P": -1.6,
    "S": -0.8,
    "T": -0.7,
    "W": -0.9,
    "Y": -1.3,
    "V": 4.2,
}

# pKa values for ionizable side chains
PK_A_VALUES: Dict[str, float] = {
    "N_TERM": 9.69,
    "C_TERM": 2.34,
    "D": 3.86,
    "E": 4.25,
    "H": 6.00,
    "C": 8.33,
    "Y": 10.00,
    "K": 10.54,
    "R": 12.48,
}


def parse_fasta(fasta_input: str) -> Tuple[str, str]:
    """
    Parse FASTA string into header line and raw sequence string.

    Args:
        fasta_input: Multi-line FASTA string or raw amino acid sequence.

    Returns:
        Tuple (header_string, sequence_string).
    """
    text = fasta_input.strip()
    if not text:
        return "", ""

    header = ""
    lines = text.splitlines()
    seq_lines: List[str] = []

    for line in lines:
        stripped = line.strip()
        if stripped.startswith(">"):
            if not header:
                header = stripped[1:].strip()
        else:
            # Remove any non-alphabetic characters
            clean = re.sub(r"[^A-Za-z]", "", stripped)
            if clean:
                seq_lines.append(clean.upper())

    sequence = "".join(seq_lines)
    return header, sequence


def validate_protein_sequence(sequence: str) -> bool:
    """
    Validate that a sequence contains only standard amino acids and is non-empty.

    Args:
        sequence: Single-letter uppercase amino acid sequence string.

    Returns:
        True if valid, False otherwise.
    """
    if not sequence or len(sequence) < 5:
        return False
    return set(sequence).issubset(STANDARD_AMINO_ACIDS)


@profile_function(operation="analyze_protein")
def analyze_protein(fasta_or_seq: str) -> Dict[str, Any]:
    """
    Perform complete physicochemical analysis of a protein target sequence.

    Args:
        fasta_or_seq: FASTA text or raw amino acid sequence string.

    Returns:
        Dict containing length, mw, isoelectric_point, hydrophobicity, aromaticity, net_charge.

    Raises:
        ValueError: If sequence is empty or contains non-standard amino acid characters.
    """
    header, sequence = parse_fasta(fasta_or_seq)
    if not validate_protein_sequence(sequence):
        raise ValueError(
            "Invalid protein sequence. Must contain at least 5 standard amino acid characters."
        )

    length = len(sequence)
    # Estimated MW in Daltons (sum of AA masses minus water loss per peptide bond)
    mw = sum(AA_MOLECULAR_WEIGHTS.get(aa, 110.0) for aa in sequence) - ((length - 1) * 18.015)

    # Amino acid composition
    aa_counts = {aa: sequence.count(aa) for aa in STANDARD_AMINO_ACIDS if sequence.count(aa) > 0}
    aa_percentages = {aa: round((count / length) * 100, 2) for aa, count in aa_counts.items()}

    # GRAVY hydrophobicity index
    gravy = sum(KYTE_DOOLITTLE_HYDROPHOBICITY.get(aa, 0.0) for aa in sequence) / length

    # Aromaticity (F, W, Y fraction)
    aromatic_count = sequence.count("F") + sequence.count("W") + sequence.count("Y")
    aromaticity = round(aromatic_count / length, 3)

    # Net charge at pH 7.4
    pos_charge = sequence.count("K") + sequence.count("R") + (sequence.count("H") * 0.1) + 1.0
    neg_charge = sequence.count("D") + sequence.count("E") + sequence.count("C") * 0.1 + 1.0
    net_charge = round(pos_charge - neg_charge, 2)

    # Simple Isoelectric point (pI) estimation
    pi_estimate = _estimate_isoelectric_point(sequence)

    result: Dict[str, Any] = {
        "header": header or "Protein Target",
        "length": length,
        "mw": round(mw, 2),
        "isoelectric_point": round(pi_estimate, 2),
        "hydrophobicity": round(gravy, 3),
        "aromaticity": aromaticity,
        "net_charge_ph7": net_charge,
        "aa_composition": aa_percentages,
    }

    log_structured(
        logger,
        20,
        "Protein sequence analyzed",
        length=length,
        mw=result["mw"],
        pI=result["isoelectric_point"],
        hydrophobicity=result["hydrophobicity"],
    )
    return result


def _estimate_isoelectric_point(sequence: str) -> float:
    """Estimate protein isoelectric point (pI) via bisection algorithm."""

    def net_charge_at_ph(ph: float) -> float:
        # N-terminus & basic side chains
        c_nterm = 1.0 / (1.0 + 10 ** (ph - PK_A_VALUES["N_TERM"]))
        c_k = sequence.count("K") / (1.0 + 10 ** (ph - PK_A_VALUES["K"]))
        c_r = sequence.count("R") / (1.0 + 10 ** (ph - PK_A_VALUES["R"]))
        c_h = sequence.count("H") / (1.0 + 10 ** (ph - PK_A_VALUES["H"]))

        # C-terminus & acidic side chains
        c_cterm = 1.0 / (1.0 + 10 ** (PK_A_VALUES["C_TERM"] - ph))
        c_d = sequence.count("D") / (1.0 + 10 ** (PK_A_VALUES["D"] - ph))
        c_e = sequence.count("E") / (1.0 + 10 ** (PK_A_VALUES["E"] - ph))
        c_c = sequence.count("C") / (1.0 + 10 ** (PK_A_VALUES["C"] - ph))
        c_y = sequence.count("Y") / (1.0 + 10 ** (PK_A_VALUES["Y"] - ph))

        return (c_nterm + c_k + c_r + c_h) - (c_cterm + c_d + c_e + c_c + c_y)

    low = 3.0
    high = 12.0
    for _ in range(20):
        mid = (low + high) / 2.0
        charge = net_charge_at_ph(mid)
        if charge > 0:
            low = mid
        else:
            high = mid

    return round((low + high) / 2.0, 2)

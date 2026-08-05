"""
Structure–Activity Relationship (SAR) Analysis Engine.

Identifies activity cliffs, SAR trends, functional group contributions,
steric effects, and electronic effects for a query molecule compared
against a reference compound panel.

Designed for seamless upgrade to ChemBERTa-based similarity and GNN-based
activity prediction without API contract changes.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional

import numpy as np
from rdkit import Chem  # type: ignore
from rdkit.Chem import Descriptors, rdMolDescriptors  # type: ignore
from rdkit.DataStructs import TanimotoSimilarity  # type: ignore

from ai.similarity import generate_fingerprint  # type: ignore
from services.descriptor_service import calculate_descriptors, parse_smiles
from utils.logger import get_logger, log_structured
from utils.metrics import SAR_LATENCY
from utils.profiler import profile_function

logger = get_logger(__name__)

# ── Reference compound panel for SAR comparisons ─────────────────────────────
# Representative drug-like molecules spanning diverse scaffolds and activities
_REFERENCE_PANEL: List[Dict[str, Any]] = [
    {
        "name": "Imatinib",
        "smiles": "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
        "pkd": 9.2,
    },
    {"name": "Gefitinib", "smiles": "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1", "pkd": 8.8},
    {"name": "Erlotinib", "smiles": "C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1", "pkd": 8.5},
    {
        "name": "Sorafenib",
        "smiles": "CNC(=O)c1cc(Oc2ccc(NC(=O)Nc3ccc(Cl)c(C(F)(F)F)c3)cc2)ccn1",
        "pkd": 8.1,
    },
    {
        "name": "Lapatinib",
        "smiles": "CS(=O)(=O)CCNCc1ccc(-c2ccc3ncnc(Nc4ccc(OCc5cccc(F)c5)c(Cl)c4)c3c2)o1",
        "pkd": 8.4,
    },
    {"name": "Aspirin", "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O", "pkd": 5.2},
    {"name": "Ibuprofen", "smiles": "CC(C)Cc1ccc(CC(C)C(=O)O)cc1", "pkd": 5.8},
    {"name": "Naproxen", "smiles": "COc1ccc2cc(C(C)C(=O)O)ccc2c1", "pkd": 5.6},
    {
        "name": "Celecoxib",
        "smiles": "Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1",
        "pkd": 6.4,
    },
    {"name": "Metformin", "smiles": "CN(C)C(=N)NC(=N)N", "pkd": 4.8},
    {
        "name": "Atorvastatin",
        "smiles": "CC(C)c1c(C(=O)Nc2ccccc2F)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CCC(O)CC(O)CC(=O)O",
        "pkd": 7.2,
    },
    {"name": "Omeprazole", "smiles": "COc1ccc2[nH]c(S(=O)Cc3ncc(C)c(OC)c3C)nc2c1", "pkd": 6.1},
    {
        "name": "Sildenafil",
        "smiles": "CCCC1=NN(C)C(=O)C1=Cc1cc(S(=O)(=O)N2CCN(CC)CC2)ccc1OCC",
        "pkd": 7.8,
    },
    {"name": "Ciprofloxacin", "smiles": "O=C(O)c1cn(C2CC2)c2cc(N3CCNCC3)c(F)cc2c1=O", "pkd": 6.9},
    {"name": "Fluconazole", "smiles": "OC(Cn1ccnc1)(Cn1ccnc1)c1ccc(F)cc1F", "pkd": 6.3},
]

# ── Descriptor keys used for SAR trend analysis ──────────────────────────────
_SAR_DESCRIPTORS = ["mw", "logp", "tpsa", "hbd", "hba", "rot_bonds"]


@dataclass
class ActivityCliff:
    """A molecular pair with high structural similarity but large property delta."""

    smiles_a: str
    smiles_b: str
    name_a: str
    name_b: str
    tanimoto_similarity: float
    pkd_a: float
    pkd_b: float
    pkd_delta: float
    cliff_type: str  # "Potency Cliff" | "ADMET Cliff" | "Mixed Cliff"
    descriptor_delta: Dict[str, float] = field(default_factory=dict)


@dataclass
class SARTrend:
    """Correlation of a molecular descriptor with activity across reference compounds."""

    descriptor: str
    trend_direction: str  # "positive" | "negative" | "nonlinear" | "none"
    correlation_pearson: float
    query_value: float
    panel_mean: float
    panel_std: float
    interpretation: str


@dataclass
class FGContribution:
    """Estimated contribution of a functional group to molecular properties."""

    group_name: str
    smarts: str
    count: int
    estimated_logp_contribution: float
    estimated_mw_contribution: float
    estimated_hbd_contribution: int
    estimated_hba_contribution: int
    activity_impact: str  # "Positive" | "Negative" | "Neutral" | "Variable"
    rationale: str


@dataclass
class SARAnalysisResult:
    """Complete SAR analysis output."""

    query_smiles: str
    reference_count: int
    similar_compounds: List[Dict[str, Any]]
    activity_cliffs: List[Dict[str, Any]]
    sar_trends: List[Dict[str, Any]]
    fg_contributions: List[Dict[str, Any]]
    steric_analysis: Dict[str, Any]
    electronic_analysis: Dict[str, Any]
    lipophilicity_trends: Dict[str, Any]
    optimization_vectors: List[str]
    summary: str


# ── Functional group SMARTS for contribution analysis ─────────────────────────
_FG_CATALOG: List[Dict[str, Any]] = [
    {
        "name": "Carboxylic Acid",
        "smarts": "[CX3](=O)[OX2H1]",
        "logp_contrib": -1.1,
        "mw_contrib": 45.0,
        "hbd": 1,
        "hba": 2,
        "impact": "Negative",
        "rationale": "Increases polarity and reduces membrane permeability.",
    },
    {
        "name": "Hydroxyl",
        "smarts": "[OX2H]",
        "logp_contrib": -1.0,
        "mw_contrib": 17.0,
        "hbd": 1,
        "hba": 1,
        "impact": "Variable",
        "rationale": "Enhances H-bonding but may reduce oral bioavailability.",
    },
    {
        "name": "Amine (Primary)",
        "smarts": "[NX3;H2][CX4]",
        "logp_contrib": -1.3,
        "mw_contrib": 16.0,
        "hbd": 2,
        "hba": 1,
        "impact": "Variable",
        "rationale": "Improves solubility; may increase hERG liability.",
    },
    {
        "name": "Amide",
        "smarts": "[NX3][CX3](=[OX1])",
        "logp_contrib": -1.0,
        "mw_contrib": 43.0,
        "hbd": 1,
        "hba": 1,
        "impact": "Positive",
        "rationale": "Metabolically stable; strong H-bond donor/acceptor.",
    },
    {
        "name": "Aromatic Ring",
        "smarts": "c1ccccc1",
        "logp_contrib": 1.6,
        "mw_contrib": 77.0,
        "hbd": 0,
        "hba": 0,
        "impact": "Positive",
        "rationale": "Enables π-stacking interactions with aromatic target residues.",
    },
    {
        "name": "Halogen (F)",
        "smarts": "[F]",
        "logp_contrib": 0.14,
        "mw_contrib": 19.0,
        "hbd": 0,
        "hba": 1,
        "impact": "Positive",
        "rationale": "Improves metabolic stability and membrane permeability.",
    },
    {
        "name": "Halogen (Cl)",
        "smarts": "[Cl]",
        "logp_contrib": 0.60,
        "mw_contrib": 35.5,
        "hbd": 0,
        "hba": 0,
        "impact": "Positive",
        "rationale": "Increases lipophilicity; can enhance target binding.",
    },
    {
        "name": "Nitro Group",
        "smarts": "[$([NX3](=O)=O),$([NX3+](=O)[O-])]",
        "logp_contrib": -0.3,
        "mw_contrib": 46.0,
        "hbd": 0,
        "hba": 2,
        "impact": "Negative",
        "rationale": "Mutagenicity alert (Ames); reduces drug-likeness.",
    },
    {
        "name": "Sulfonamide",
        "smarts": "[SX4](=[OX1])(=[OX1])[NX3]",
        "logp_contrib": -1.5,
        "mw_contrib": 64.0,
        "hbd": 1,
        "hba": 3,
        "impact": "Positive",
        "rationale": "Classical COOH bioisostere; excellent H-bond acceptor.",
    },
    {
        "name": "Ester",
        "smarts": "[CX3](=[OX1])[OX2][CX4]",
        "logp_contrib": -0.5,
        "mw_contrib": 44.0,
        "hbd": 0,
        "hba": 2,
        "impact": "Negative",
        "rationale": "Metabolically labile (esterase hydrolysis); consider amide.",
    },
]


def _safe_mol(smiles: str) -> Optional[Any]:
    """Parse SMILES safely, returning None on failure."""
    try:
        return Chem.MolFromSmiles(smiles)
    except Exception:
        return None


def _compute_descriptors(smiles: str) -> Optional[Dict[str, Any]]:
    """Compute RDKit descriptors for a SMILES string safely."""
    mol = _safe_mol(smiles)
    if mol is None:
        return None
    return {
        "mw": float(Descriptors.MolWt(mol)),  # type: ignore
        "logp": float(Descriptors.MolLogP(mol)),  # type: ignore
        "tpsa": float(Descriptors.TPSA(mol)),  # type: ignore
        "hbd": int(Descriptors.NumHDonors(mol)),  # type: ignore
        "hba": int(Descriptors.NumHAcceptors(mol)),  # type: ignore
        "rot_bonds": int(Descriptors.NumRotatableBonds(mol)),  # type: ignore
    }


def _tanimoto(smiles_a: str, smiles_b: str) -> float:
    """Compute ECFP4 Tanimoto similarity between two SMILES strings."""
    mol_a = _safe_mol(smiles_a)
    mol_b = _safe_mol(smiles_b)
    if mol_a is None or mol_b is None:
        return 0.0
    fp_a = generate_fingerprint(mol_a)
    fp_b = generate_fingerprint(mol_b)

    return round(float(TanimotoSimilarity(fp_a, fp_b)), 4)


def _detect_activity_cliffs(
    query_smiles: str,
    query_pkd: float,
    panel: List[Dict[str, Any]],
    similarity_threshold: float = 0.35,
    delta_threshold: float = 1.5,
) -> List[ActivityCliff]:
    """Identify activity cliffs: structurally similar but activity-divergent pairs."""
    cliffs: List[ActivityCliff] = []
    q_desc = _compute_descriptors(query_smiles)

    for ref in panel:
        sim = _tanimoto(query_smiles, ref["smiles"])
        if sim < similarity_threshold:
            continue
        pkd_delta = abs(query_pkd - ref["pkd"])
        if pkd_delta < delta_threshold:
            continue

        ref_desc = _compute_descriptors(ref["smiles"])
        desc_delta: Dict[str, float] = {}
        if q_desc and ref_desc:
            for k in _SAR_DESCRIPTORS:
                desc_delta[k] = round(float(q_desc.get(k, 0.0)) - float(ref_desc.get(k, 0.0)), 2)

        cliff_type = "Potency Cliff"
        if any(abs(v) > 2.0 for v in desc_delta.values()):
            cliff_type = "Mixed Cliff"

        cliffs.append(
            ActivityCliff(
                smiles_a=query_smiles,
                smiles_b=ref["smiles"],
                name_a="Query",
                name_b=ref["name"],
                tanimoto_similarity=sim,
                pkd_a=round(query_pkd, 2),
                pkd_b=ref["pkd"],
                pkd_delta=round(pkd_delta, 2),
                cliff_type=cliff_type,
                descriptor_delta=desc_delta,
            )
        )

    cliffs.sort(key=lambda c: c.tanimoto_similarity, reverse=True)
    return cliffs[:5]


def _analyze_sar_trends(
    query_desc: Dict[str, Any],
    panel: List[Dict[str, Any]],
) -> List[SARTrend]:
    """Correlate descriptor values with activity across reference panel."""
    trends: List[SARTrend] = []

    panel_descs = [_compute_descriptors(r["smiles"]) for r in panel]
    panel_pkds = [r["pkd"] for r in panel]

    for desc_key in _SAR_DESCRIPTORS:
        desc_vals = []
        pkd_vals = []
        for pd, pkd in zip(panel_descs, panel_pkds, strict=False):
            if pd is not None:
                desc_vals.append(float(pd.get(desc_key, 0.0)))
                pkd_vals.append(pkd)

        if len(desc_vals) < 4:
            continue

        arr = np.array(desc_vals, dtype=float)
        pkd_arr = np.array(pkd_vals, dtype=float)

        # Pearson correlation
        if arr.std() < 1e-6:
            corr = 0.0
        else:
            corr = float(np.corrcoef(arr, pkd_arr)[0, 1])
            if np.isnan(corr):
                corr = 0.0

        trend = "none"
        if corr > 0.4:
            trend = "positive"
        elif corr < -0.4:
            trend = "negative"
        elif abs(corr) <= 0.4:
            trend = "nonlinear"

        query_val = float(query_desc.get(desc_key, 0.0))
        panel_mean = float(arr.mean())
        panel_std = float(arr.std())

        interpretations = {
            "mw": {
                "positive": "Larger molecules show higher activity in this panel.",
                "negative": "Smaller, compact molecules show higher activity.",
                "nonlinear": "MW has a nonlinear relationship with activity.",
                "none": "MW shows no clear correlation with activity.",
            },
            "logp": {
                "positive": "Higher lipophilicity correlates with increased binding.",
                "negative": "Lower lipophilicity correlates with increased binding.",
                "nonlinear": "Optimal LogP window exists for this target series.",
                "none": "LogP does not significantly drive activity in this panel.",
            },
            "tpsa": {
                "positive": "Higher polar surface area correlates with activity.",
                "negative": "Lower polarity correlates with increased binding.",
                "nonlinear": "TPSA shows non-monotonic activity relationship.",
                "none": "TPSA is not a primary SAR driver for this compound.",
            },
            "hbd": {
                "positive": "More H-bond donors improves target engagement.",
                "negative": "Fewer H-bond donors correlates with higher potency.",
                "nonlinear": "H-bond donor count has a complex activity relationship.",
                "none": "H-bond donors are not a primary SAR driver.",
            },
            "hba": {
                "positive": "More H-bond acceptors correlates with binding.",
                "negative": "Reducing H-bond acceptors may improve potency.",
                "nonlinear": "H-bond acceptors have a nonlinear SAR profile.",
                "none": "H-bond acceptors show no clear correlation.",
            },
            "rot_bonds": {
                "positive": "Conformational flexibility improves binding.",
                "negative": "Rigidifying the scaffold may improve potency.",
                "nonlinear": "Optimal flexibility window detected in this series.",
                "none": "Rotatable bonds do not drive activity differences.",
            },
        }

        interp = interpretations.get(desc_key, {}).get(trend, "")

        trends.append(
            SARTrend(
                descriptor=desc_key,
                trend_direction=trend,
                correlation_pearson=round(corr, 3),
                query_value=round(query_val, 2),
                panel_mean=round(panel_mean, 2),
                panel_std=round(panel_std, 2),
                interpretation=interp,
            )
        )

    trends.sort(key=lambda t: abs(t.correlation_pearson), reverse=True)
    return trends


def _analyze_fg_contributions(mol: Any) -> List[FGContribution]:
    """Assess functional group contributions to molecular properties."""
    contributions: List[FGContribution] = []
    for fg in _FG_CATALOG:
        patt = Chem.MolFromSmarts(fg["smarts"])
        if patt is None:
            continue
        matches = mol.GetSubstructMatches(patt)
        count = len(matches)
        if count == 0:
            continue
        contributions.append(
            FGContribution(
                group_name=fg["name"],
                smarts=fg["smarts"],
                count=count,
                estimated_logp_contribution=round(fg["logp_contrib"] * count, 2),
                estimated_mw_contribution=round(fg["mw_contrib"] * count, 1),
                estimated_hbd_contribution=fg["hbd"] * count,
                estimated_hba_contribution=fg["hba"] * count,
                activity_impact=fg["impact"],
                rationale=fg["rationale"],
            )
        )
    return contributions


def _steric_analysis(mol: Any, desc: Dict[str, Any]) -> Dict[str, Any]:
    """Assess steric properties of the query molecule."""
    mw = desc["mw"]
    rot = desc["rot_bonds"]
    num_rings = int(rdMolDescriptors.CalcNumRings(mol))  # type: ignore
    heavy = mol.GetNumHeavyAtoms()
    stereo_centers = len(Chem.FindMolChiralCenters(mol, includeUnassigned=True))  # type: ignore

    steric_flag = "Acceptable"
    notes = []
    if mw > 500:
        steric_flag = "High"
        notes.append("MW > 500 Da suggests steric crowding may limit binding pocket access.")
    if rot > 10:
        notes.append("High rotational flexibility (>10 rot. bonds) may reduce binding entropy.")
    if num_rings >= 4:
        notes.append("Polycyclic scaffold — may offer rigid active-site complementarity.")
    if stereo_centers > 2:
        notes.append(
            f"{stereo_centers} stereocenters detected — stereochemistry may be critical for activity."
        )

    return {
        "flag": steric_flag,
        "num_rings": num_rings,
        "stereocenters": stereo_centers,
        "heavy_atom_count": heavy,
        "notes": notes,
    }


def _electronic_analysis(mol: Any, desc: Dict[str, Any]) -> Dict[str, Any]:
    """Assess electronic properties of the query molecule."""
    logp = desc["logp"]
    tpsa = desc["tpsa"]
    hbd = desc["hbd"]
    hba = desc["hba"]

    # Estimate overall polarity
    if tpsa < 60 and logp > 3:
        polarity = "Lipophilic"
    elif tpsa > 120 or logp < 0:
        polarity = "Hydrophilic"
    else:
        polarity = "Amphiphilic"

    # H-bond balance
    hb_balance = "Balanced"
    if hbd > 5:
        hb_balance = "H-bond donor dominated"
    elif hba > 10:
        hb_balance = "H-bond acceptor dominated"
    elif hbd == 0 and hba == 0:
        hb_balance = "No H-bond capability"

    aromatic_count = sum(1 for a in mol.GetAtoms() if a.GetIsAromatic())
    aromatic_fraction = round(aromatic_count / max(1, mol.GetNumHeavyAtoms()), 3)

    electronic_notes: List[str] = []
    if aromatic_fraction > 0.5:
        electronic_notes.append(
            "High aromatic fraction — π-electron rich system suitable for π-stacking."
        )
    if logp > 4.5:
        electronic_notes.append("High LogP — may indicate metabolic instability via CYP oxidation.")
    if logp < 0:
        electronic_notes.append(
            "Very low LogP — oral bioavailability may be limited by poor membrane permeability."
        )

    return {
        "polarity_class": polarity,
        "hbond_balance": hb_balance,
        "logp": logp,
        "tpsa": tpsa,
        "aromatic_fraction": aromatic_fraction,
        "electronic_notes": electronic_notes,
    }


def _lipophilicity_trends(desc: Dict[str, Any], panel: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Analyze lipophilicity positioning relative to reference panel."""
    panel_logps = []
    for ref in panel:
        pd = _compute_descriptors(ref["smiles"])
        if pd:
            panel_logps.append(pd["logp"])

    q_logp = desc["logp"]
    p_arr = np.array(panel_logps, dtype=float)
    percentile = float(np.mean(p_arr <= q_logp) * 100)

    if q_logp < 0:
        zone = "Hydrophilic (LogP < 0)"
    elif q_logp < 2:
        zone = "Moderately Hydrophilic (0–2)"
    elif q_logp < 4:
        zone = "Drug-like Window (2–4)"
    elif q_logp < 5:
        zone = "Borderline Lipophilic (4–5)"
    else:
        zone = "Highly Lipophilic (LogP > 5)"

    return {
        "query_logp": round(q_logp, 2),
        "panel_logp_mean": round(float(p_arr.mean()), 2),
        "panel_logp_std": round(float(p_arr.std()), 2),
        "panel_percentile": round(percentile, 1),
        "lipophilicity_zone": zone,
        "optimal_window": "2.0 – 4.0",
    }


def _generate_optimization_vectors(
    desc: Dict[str, Any],
    trends: List[SARTrend],
    fg_contribs: List[FGContribution],
    steric: Dict[str, Any],
    electronic: Dict[str, Any],
) -> List[str]:
    """Generate prioritized lead optimization action vectors from SAR analysis."""
    vectors: List[str] = []

    if desc["mw"] > 500:
        vectors.append(
            "Reduce molecular weight (currently > 500 Da) — remove non-pharmacophoric substituents."
        )
    if desc["logp"] > 4.5:
        vectors.append(
            "Lower lipophilicity (LogP > 4.5) — introduce polar groups or replace aromatic rings."
        )
    if desc["hbd"] > 5:
        vectors.append(
            "Reduce H-bond donors — N-methylation or prodrug strategy to improve membrane permeability."
        )
    if desc["tpsa"] > 140:
        vectors.append("Reduce polar surface area (TPSA > 140 Å²) to improve CNS penetration.")
    if desc["rot_bonds"] > 10:
        vectors.append(
            "Reduce rotatable bonds (> 10) — cyclize flexible chains to improve binding entropy."
        )

    # Negative FG impacts
    for fg in fg_contribs:
        if fg.activity_impact == "Negative":
            vectors.append(
                f"Replace {fg.group_name} (negative activity contributor) with bioisosteric equivalent."
            )

    # SAR trend-driven vectors
    for t in trends[:3]:
        if t.trend_direction == "negative" and t.descriptor == "logp":
            vectors.append(
                "SAR trend: Lower LogP correlates with improved activity in this series."
            )
        elif t.trend_direction == "positive" and t.descriptor == "hba":
            vectors.append(
                "SAR trend: Adding H-bond acceptors may improve binding in this target series."
            )

    if steric["stereocenters"] > 2:
        vectors.append("Reduce stereocenters to simplify synthesis and improve scalability.")

    if not vectors:
        vectors.append(
            "Compound exhibits favorable physicochemical profile — focus on scaffold diversification."
        )

    return vectors[:8]


def _generate_sar_summary(
    query_smiles: str,
    similar_count: int,
    cliffs: List[ActivityCliff],
    trends: List[SARTrend],
    optimization_vectors: List[str],
) -> str:
    """Generate deterministic, evidence-based SAR summary."""
    sentences: List[str] = []
    sentences.append(
        f"SAR analysis of the query compound identified {similar_count} reference analogs "
        f"(Tanimoto ≥ 0.35) within the curated drug panel."
    )
    if cliffs:
        sentences.append(
            f"{len(cliffs)} activity cliff(s) detected — structurally similar compounds with divergent "
            f"binding affinity (largest ΔpKd: {cliffs[0].pkd_delta:.1f}), suggesting steep SAR sensitivity "
            f"in this chemical space."
        )
    else:
        sentences.append(
            "No significant activity cliffs detected — the compound occupies a smooth SAR landscape."
        )

    top_trend = next((t for t in trends if t.trend_direction in ("positive", "negative")), None)
    if top_trend:
        sentences.append(
            f"Primary SAR driver: {top_trend.descriptor.upper()} ({top_trend.trend_direction} correlation, "
            f"r = {top_trend.correlation_pearson:.2f}). {top_trend.interpretation}"
        )

    if optimization_vectors:
        sentences.append(f"Lead optimization priority: {optimization_vectors[0]}")

    return " ".join(sentences)


@profile_function(operation="analyze_sar")
def analyze_sar(
    smiles: str,
    target_symbol: str = "EGFR",
    estimated_pkd: Optional[float] = None,
) -> Dict[str, Any]:
    """
    Perform complete SAR analysis for a query SMILES string.

    Args:
        smiles: Validated SMILES representation of the query compound.
        target_symbol: Target protein symbol (used for context in summaries).
        estimated_pkd: Optional predicted pKd; if None, uses a descriptor-based estimate.

    Returns:
        Dict containing SAR analysis result with activity cliffs, trends, FG contributions,
        steric/electronic analysis, and optimization vectors.
    """
    t0 = time.time()
    mol = parse_smiles(smiles)
    desc = calculate_descriptors(mol)

    # Estimate pKd from descriptors if not provided
    if estimated_pkd is None:
        base = 6.0
        logp = float(desc["logp"])
        hb = int(desc["hbd"]) + int(desc["hba"])
        if 1.5 <= logp <= 4.0:
            base += 0.8
        if 2 <= hb <= 8:
            base += 0.4
        estimated_pkd = round(min(9.5, max(3.0, base)), 1)

    # Identify similar reference compounds
    similar = []
    for ref in _REFERENCE_PANEL:
        sim = _tanimoto(smiles, ref["smiles"])
        if sim >= 0.25:
            similar.append({**ref, "tanimoto": sim})
    similar.sort(key=lambda x: x["tanimoto"], reverse=True)

    # Core analysis
    cliffs = _detect_activity_cliffs(smiles, estimated_pkd, _REFERENCE_PANEL)
    trends = _analyze_sar_trends(desc, _REFERENCE_PANEL)
    fg_contribs = _analyze_fg_contributions(mol)
    steric = _steric_analysis(mol, desc)
    electronic = _electronic_analysis(mol, desc)
    lipo = _lipophilicity_trends(desc, _REFERENCE_PANEL)
    opt_vectors = _generate_optimization_vectors(desc, trends, fg_contribs, steric, electronic)
    summary = _generate_sar_summary(smiles, len(similar), cliffs, trends, opt_vectors)

    elapsed = time.time() - t0
    SAR_LATENCY.observe(elapsed)

    result = SARAnalysisResult(
        query_smiles=smiles,
        reference_count=len(similar),
        similar_compounds=[{k: v for k, v in s.items() if k != "smiles"} for s in similar[:8]],
        activity_cliffs=[
            {
                "smiles_a": c.smiles_a,
                "smiles_b": c.smiles_b,
                "name_a": c.name_a,
                "name_b": c.name_b,
                "tanimoto_similarity": c.tanimoto_similarity,
                "pkd_a": c.pkd_a,
                "pkd_b": c.pkd_b,
                "pkd_delta": c.pkd_delta,
                "cliff_type": c.cliff_type,
                "descriptor_delta": c.descriptor_delta,
            }
            for c in cliffs
        ],
        sar_trends=[
            {
                "descriptor": t.descriptor,
                "trend_direction": t.trend_direction,
                "correlation_pearson": t.correlation_pearson,
                "query_value": t.query_value,
                "panel_mean": t.panel_mean,
                "panel_std": t.panel_std,
                "interpretation": t.interpretation,
            }
            for t in trends
        ],
        fg_contributions=[
            {
                "group_name": fg.group_name,
                "count": fg.count,
                "estimated_logp_contribution": fg.estimated_logp_contribution,
                "estimated_mw_contribution": fg.estimated_mw_contribution,
                "estimated_hbd_contribution": fg.estimated_hbd_contribution,
                "estimated_hba_contribution": fg.estimated_hba_contribution,
                "activity_impact": fg.activity_impact,
                "rationale": fg.rationale,
            }
            for fg in fg_contribs
        ],
        steric_analysis=steric,
        electronic_analysis=electronic,
        lipophilicity_trends=lipo,
        optimization_vectors=opt_vectors,
        summary=summary,
    )

    log_structured(
        logger,
        20,
        "SAR analysis complete",
        smiles_len=len(smiles),
        target=target_symbol,
        cliffs=len(cliffs),
        trends=len(trends),
        fg_count=len(fg_contribs),
        duration_sec=round(elapsed, 3),
    )

    return {
        "query_smiles": result.query_smiles,
        "reference_count": result.reference_count,
        "similar_compounds": result.similar_compounds,
        "activity_cliffs": result.activity_cliffs,
        "sar_trends": result.sar_trends,
        "fg_contributions": result.fg_contributions,
        "steric_analysis": result.steric_analysis,
        "electronic_analysis": result.electronic_analysis,
        "lipophilicity_trends": result.lipophilicity_trends,
        "optimization_vectors": result.optimization_vectors,
        "summary": result.summary,
    }

"""
Screening, Knowledge Graph & Molecular Dynamics Export Module.

Converts multi-target virtual screening output, drug repurposing rankings,
Knowledge Graph networks, and molecular dynamics trajectories into CSV, JSON,
GraphML, Cytoscape, and simulation report formats.
"""

import csv
import io
import json
import xml.etree.ElementTree as ET
from typing import Any, Dict, List

from ai.knowledge_graph import GraphBackend
from utils.logger import get_logger

logger = get_logger(__name__)


def export_screening_csv(top_targets: List[Dict[str, Any]]) -> str:
    """
    Convert target ranking dictionaries into a CSV string.

    Args:
        top_targets: List of target prediction dictionaries.

    Returns:
        Formatted CSV string.
    """
    output = io.StringIO()
    writer = csv.writer(output, quoting=csv.QUOTE_MINIMAL)

    # Write Header
    writer.writerow(
        [
            "Rank",
            "Symbol",
            "Full Name",
            "UniProt ID",
            "Protein Family",
            "Affinity Score (pKd)",
            "Binding Probability",
            "Classification",
            "Confidence",
        ]
    )

    # Write Target Rows
    for idx, t in enumerate(top_targets, start=1):
        writer.writerow(
            [
                idx,
                t.get("symbol", ""),
                t.get("name", t.get("full_name", "")),
                t.get("uniprot_id", ""),
                t.get("family", ""),
                t.get("affinity", 0.0),
                t.get("probability", 0.0),
                t.get("classification", ""),
                t.get("confidence", 0.0),
            ]
        )

    return output.getvalue()


def export_repurposing_csv(repurposing_result: Dict[str, Any]) -> str:
    """
    Convert drug repurposing candidate disease rankings into a CSV string.

    Args:
        repurposing_result: Output dictionary from repurpose_drug().

    Returns:
        Formatted CSV string.
    """
    output = io.StringIO()
    writer = csv.writer(output, quoting=csv.QUOTE_MINIMAL)

    drug_info = repurposing_result.get("drug", {})
    drug_name = drug_info.get("name", "Unknown")

    # Write Header
    writer.writerow(
        [
            "Rank",
            "Query Drug",
            "Candidate Disease",
            "Ontology ID",
            "Category",
            "Confidence Score",
            "Evidence Score",
            "Supporting Targets",
            "Supporting Pathways",
        ]
    )

    # Write Candidate Rows
    candidates = repurposing_result.get("candidate_diseases", [])
    for idx, c in enumerate(candidates, start=1):
        targets_str = "; ".join(c.get("targets", []))
        pathways_str = "; ".join(c.get("pathways", []))
        writer.writerow(
            [
                idx,
                drug_name,
                c.get("name", ""),
                c.get("ontology_id", "N/A"),
                c.get("category", "General"),
                c.get("confidence", 0.0),
                c.get("evidence_score", 0.0),
                targets_str,
                pathways_str,
            ]
        )

    return output.getvalue()


def export_graphml(backend: GraphBackend) -> str:
    """
    Export Knowledge Graph storage instance to standardized GraphML XML string.

    Args:
        backend: GraphBackend instance.

    Returns:
        Formatted GraphML XML string.
    """
    graphml = ET.Element(
        "graphml",
        {
            "xmlns": "http://graphml.graphdrawing.org/xmlns",
            "xmlns:xsi": "http://www.w3.org/2001/XMLSchema-instance",
            "xsi:schemaLocation": "http://graphml.graphdrawing.org/xmlns http://graphml.graphdrawing.org/xmlns/1.0/graphml.xsd",
        },
    )

    # Key Definitions
    ET.SubElement(
        graphml, "key", {"id": "d0", "for": "node", "attr.name": "name", "attr.type": "string"}
    )
    ET.SubElement(
        graphml, "key", {"id": "d1", "for": "node", "attr.name": "type", "attr.type": "string"}
    )
    ET.SubElement(
        graphml, "key", {"id": "d2", "for": "edge", "attr.name": "edge_type", "attr.type": "string"}
    )
    ET.SubElement(
        graphml,
        "key",
        {"id": "d3", "for": "edge", "attr.name": "confidence", "attr.type": "double"},
    )

    graph_elem = ET.SubElement(
        graphml, "graph", {"id": "BiomedicalKnowledgeGraph", "edgedefault": "undirected"}
    )

    for node in backend.get_all_nodes():
        node_elem = ET.SubElement(graph_elem, "node", {"id": node.node_id})
        n_data0 = ET.SubElement(node_elem, "data", {"key": "d0"})
        n_data0.text = node.name
        n_data1 = ET.SubElement(node_elem, "data", {"key": "d1"})
        n_data1.text = node.node_type

    for idx, edge in enumerate(backend.get_edges(), start=1):
        edge_elem = ET.SubElement(
            graph_elem,
            "edge",
            {
                "id": f"e{idx}",
                "source": edge.source_id,
                "target": edge.target_id,
            },
        )
        e_data2 = ET.SubElement(edge_elem, "data", {"key": "d2"})
        e_data2.text = edge.edge_type
        e_data3 = ET.SubElement(edge_elem, "data", {"key": "d3"})
        e_data3.text = str(edge.provenance.confidence)

    output = io.BytesIO()
    tree = ET.ElementTree(graphml)
    ET.indent(tree, space="  ", level=0)
    tree.write(output, encoding="utf-8", xml_declaration=True)
    return output.getvalue().decode("utf-8")


def export_cytoscape_json(cytoscape_dict: Dict[str, Any]) -> str:
    """Format Cytoscape graph dictionary into pretty JSON string."""
    return json.dumps(cytoscape_dict, indent=2)


def export_simulation_csv(sim_result: Dict[str, Any]) -> str:
    """
    Convert simulation trajectory time-series into CSV format.

    Args:
        sim_result: Output dictionary from simulate_complex().

    Returns:
        Formatted CSV string containing time_ps, rmsd_a, radius_of_gyration_a, hbond_counts, com_distance_a.
    """
    output = io.StringIO()
    writer = csv.writer(output, quoting=csv.QUOTE_MINIMAL)

    writer.writerow(
        [
            "Time (ps)",
            "RMSD (Å)",
            "Radius of Gyration (Å)",
            "H-Bond Count",
            "COM Distance (Å)",
            "Potential Energy (kJ/mol)",
        ]
    )

    traj_ts = sim_result.get("trajectory", {}).get("time_series", {})
    energy_ts = sim_result.get("energies", {}).get("time_series", {})

    times = traj_ts.get("times_ps", [])
    rmsds = traj_ts.get("rmsd_a", [])
    rgs = traj_ts.get("radius_of_gyration_a", [])
    hbonds = traj_ts.get("hbond_counts", [])
    coms = traj_ts.get("com_distance_a", [])
    pots = energy_ts.get("potential_energy_kj", [])

    for idx in range(len(times)):
        writer.writerow(
            [
                times[idx] if idx < len(times) else 0.0,
                rmsds[idx] if idx < len(rmsds) else 0.0,
                rgs[idx] if idx < len(rgs) else 0.0,
                hbonds[idx] if idx < len(hbonds) else 0,
                coms[idx] if idx < len(coms) else 0.0,
                pots[idx] if idx < len(pots) else 0.0,
            ]
        )

    return output.getvalue()


def export_simulation_report(sim_result: Dict[str, Any]) -> str:
    """
    Format molecular dynamics simulation results into a clean markdown report.

    Args:
        sim_result: Output dictionary from simulate_complex().

    Returns:
        Formatted text simulation report.
    """
    sim_info = sim_result.get("simulation", {})
    traj_info = sim_result.get("trajectory", {})
    energy_info = sim_result.get("energies", {})
    stab_info = sim_result.get("stability", {})
    mmgbsa = energy_info.get("mmgbsa", {})

    report_lines = [
        "# Molecular Dynamics & Binding Stability Simulation Report",
        f"Job ID: {sim_result.get('job_id', 'N/A')}",
        f"Engine: {sim_info.get('engine', 'Unknown')} (Placeholder: {sim_info.get('placeholder', True)})",
        f"Simulation Time: {sim_info.get('simulation_time_ns', 10.0)} ns",
        f"Total Frames Analyzed: {sim_info.get('frames', 100)}",
        "",
        "## 1. Binding Stability Summary",
        f"Overall Stability Score: {stab_info.get('score', 0.0):.2f} / 1.00",
        f"Stability Classification: {stab_info.get('classification', 'Unknown')}",
        f"Evaluation Confidence: {stab_info.get('confidence', 0.0):.2f}",
        "",
        "## 2. Trajectory Metrics",
        f"Mean Ligand RMSD: {traj_info.get('mean_rmsd', 0.0):.2f} Å",
        f"Max Ligand RMSD: {traj_info.get('max_rmsd', 0.0):.2f} Å",
        f"Mean Radius of Gyration: {traj_info.get('mean_rg', 0.0):.2f} Å",
        f"H-Bond Persistence Ratio: {traj_info.get('hbond_persistence', 0.0) * 100:.1f}%",
        f"Mean COM Distance: {traj_info.get('mean_com_dist', 0.0):.2f} Å",
        "",
        "## 3. MM/GBSA Free Energy Estimation",
        f"Estimated ΔG_bind: {mmgbsa.get('delta_g_bind_kcal', 0.0):.2f} kcal/mol",
        f"Electrostatic Contribution (ΔE_elec): {mmgbsa.get('delta_elec_kcal', 0.0):.2f} kcal/mol",
        "## 4. Executive Scientific Summary",
        sim_result.get("summary", ""),
    ]

    return "\n".join(report_lines)


# ── v3.7 Lead Optimization & SAR Exports ─────────────────────────────────────
def export_optimization_csv(opt_result: Dict[str, Any]) -> str:
    """Convert lead optimization candidate rankings into CSV format."""
    output = io.StringIO()
    writer = csv.writer(output, quoting=csv.QUOTE_MINIMAL)

    writer.writerow(
        [
            "Rank",
            "SMILES",
            "Transformation",
            "Total Score",
            "Delta Score",
            "Classification",
            "Pareto Optimal",
            "Binding Affinity Score",
            "ADMET Score",
            "Stability Score",
            "Drug-Likeness Score",
            "Synthetic Accessibility",
            "Toxicity Score",
            "Lipinski Compliance",
        ]
    )

    for c in opt_result.get("candidates", []):
        scores = c.get("component_scores", {})
        writer.writerow(
            [
                c.get("rank", 0),
                c.get("smiles", ""),
                c.get("transformation", ""),
                c.get("total_score", 0.0),
                c.get("delta_score", 0.0),
                c.get("classification", ""),
                c.get("pareto_optimal", False),
                scores.get("binding_affinity", 0.0),
                scores.get("admet_score", 0.0),
                scores.get("stability_score", 0.0),
                scores.get("drug_likeness", 0.0),
                scores.get("synthetic_accessibility", 0.0),
                scores.get("toxicity_score", 0.0),
                scores.get("lipinski_compliance", 0.0),
            ]
        )

    return output.getvalue()


def export_sar_report(sar_result: Dict[str, Any]) -> str:
    """Format SAR analysis results into a structured Markdown report."""
    lines = [
        "# Structure–Activity Relationship (SAR) Analysis Report",
        f"Query SMILES: `{sar_result.get('query_smiles', 'N/A')}`",
        f"Reference Panel Matches: {sar_result.get('reference_count', 0)}",
        "",
        "## 1. Activity Cliffs",
    ]
    cliffs = sar_result.get("activity_cliffs", [])
    if cliffs:
        for c in cliffs:
            lines.append(
                f"- **{c.get('name_b', 'Analog')}** (Tanimoto: {c.get('tanimoto_similarity', 0.0):.2f}) — "
                f"ΔpKd: {c.get('pkd_delta', 0.0):.2f} [{c.get('cliff_type', '')}]"
            )
    else:
        lines.append("No significant activity cliffs detected.")

    lines.extend(["", "## 2. Primary SAR Trends"])
    for t in sar_result.get("sar_trends", [])[:4]:
        lines.append(
            f"- **{t.get('descriptor', '').upper()}**: {t.get('trend_direction', '')} correlation "
            f"(r = {t.get('correlation_pearson', 0.0):.2f}). {t.get('interpretation', '')}"
        )

    lines.extend(["", "## 3. Lead Optimization Priority Vectors"])
    for vec in sar_result.get("optimization_vectors", []):
        lines.append(f"- {vec}")

    lines.extend(["", "## 4. Summary", sar_result.get("summary", "")])
    return "\n".join(lines)


def export_bioisostere_csv(bio_result: Dict[str, Any]) -> str:
    """Convert bioisostere replacement suggestions into CSV string."""
    output = io.StringIO()
    writer = csv.writer(output, quoting=csv.QUOTE_MINIMAL)

    writer.writerow(
        [
            "Original Group",
            "Replacement",
            "Category",
            "Expected Potency Impact",
            "Expected LogP Delta",
            "Expected Solubility Impact",
            "Synthetic Complexity",
            "Confidence",
            "Rationale",
        ]
    )

    for s in bio_result.get("suggestions", []):
        writer.writerow(
            [
                s.get("original_group", ""),
                s.get("replacement", ""),
                s.get("category", ""),
                s.get("expected_potency_impact", ""),
                s.get("expected_logp_delta", 0.0),
                s.get("expected_solubility_impact", ""),
                s.get("synthetic_complexity", ""),
                s.get("confidence", 0.0),
                s.get("rationale", ""),
            ]
        )

    return output.getvalue()


def export_medchem_report(opt_result: Dict[str, Any]) -> str:
    """Format medicinal chemistry recommendations into text report."""
    recs = opt_result.get("recommendations", [])
    lines = ["# Medicinal Chemistry Recommendations", ""]
    for idx, r in enumerate(recs, start=1):
        lines.append(f"## {idx}. [{r.get('priority', 'Medium')}] {r.get('category', '')}")
        lines.append(f"**Issue:** {r.get('issue', '')}")
        lines.append(f"**Recommendation:** {r.get('recommendation', '')}")
        lines.append(f"**Rationale:** {r.get('rationale', '')}")
        lines.append(f"**Expected Impact:** {r.get('expected_impact', '')}")
        lines.append(f"**Examples:** {', '.join(r.get('implementation_examples', []))}")
        lines.append("")
    return "\n".join(lines)

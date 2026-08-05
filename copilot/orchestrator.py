"""
Master Workflow Orchestrator for Version 4.5 AI Copilot.
"""

from __future__ import annotations

import time
import uuid
from typing import Any, Dict, Optional

from ai.binding_affinity import predict_binding_affinity
from ai.docking import dock_molecule
from ai.druglikeness import evaluate_drug_likeness
from ai.functional_groups import detect_functional_groups
from ai.inference import predict_admet
from ai.lead_optimization import optimize_lead
from ai.repurposing import repurpose_drug
from ai.virtual_screening import screen_compound
from copilot.explanation_engine import ExplanationEngine
from copilot.recommendation_engine import RecommendationEngine
from copilot.workflow_engine import WorkflowTracker
from services import descriptor_service, graph_service, pubchem_service
from utils.logger import get_logger, log_structured
from utils.metrics import (
    COPILOT_LATENCY,
    RECOMMENDATION_LATENCY,
    WORKFLOW_DURATION,
    WORKFLOW_FAILURE,
    WORKFLOW_SUCCESS,
)
from utils.profiler import profile_function
from workspace.project_manager import global_project_manager
from workspace.report_builder import ReportBuilder

logger = get_logger(__name__)


class CopilotOrchestrator:
    """Master workflow orchestrator executing all 14 discovery steps in sequence."""

    @profile_function(operation="copilot_master_workflow")
    def run_master_workflow(
        self,
        smiles_or_name: str,
        target_symbol: str = "EGFR",
        tracker: Optional[WorkflowTracker] = None,
    ) -> Dict[str, Any]:
        t0 = time.time()
        workflow_id = tracker.workflow_id if tracker else f"wf_{uuid.uuid4().hex[:8]}"

        try:
            # 1. Resolve Compound
            if tracker:
                tracker.update_step("Resolving Compound", 5)
            smiles = smiles_or_name.strip()
            if not ("=" in smiles or "C" in smiles or "N" in smiles or "O" in smiles):
                try:
                    pub_res = pubchem_service.lookup_compound(smiles)
                    if pub_res and "smiles" in pub_res:
                        smiles = pub_res["smiles"]
                except Exception:
                    pass

            mol = descriptor_service.parse_smiles(smiles)

            # 2. Descriptor Calculation
            if tracker:
                tracker.update_step("Calculating Descriptors", 15)
            descriptors = descriptor_service.calculate_descriptors(mol)

            # 3 & 4. Molecular Intelligence & Drug-likeness
            if tracker:
                tracker.update_step("Analyzing Molecular Intelligence", 25)
            druglikeness = evaluate_drug_likeness(mol)
            fg_list = detect_functional_groups(mol)
            mol_intel = {
                "drug_likeness": druglikeness,
                "functional_groups": fg_list,
                "qed": druglikeness.get("qed", 0.5),
            }

            # 5. ADMET Prediction
            if tracker:
                tracker.update_step("Predicting ADMET Profile", 35)
            admet_res = predict_admet(smiles)

            # 6. Binding Affinity Prediction
            if tracker:
                tracker.update_step("Predicting Binding Affinity", 45)
            from ai.target_database import TARGET_DATABASE, get_target_fasta

            fasta_seq = get_target_fasta(target_symbol) or TARGET_DATABASE["EGFR"]["fasta"]
            affinity_res = predict_binding_affinity(smiles, target_fasta=fasta_seq)

            # 7. Virtual Screening
            if tracker:
                tracker.update_step("Screening Multi-Target Panel", 55)
            screening_res = screen_compound(smiles, top_n=5)

            # 8. Molecular Docking
            if tracker:
                tracker.update_step("Executing 3D Molecular Docking", 65)
            docking_res = dock_molecule(smiles, target_symbol_or_pdb=target_symbol)

            # 9. Knowledge Graph Search
            if tracker:
                tracker.update_step("Searching Knowledge Graph", 75)
            kg_stats = graph_service.get_graph_stats()

            # 10. Drug Repurposing
            if tracker:
                tracker.update_step("Analyzing Drug Repurposing Indications", 82)
            repurposing_res = repurpose_drug(drug_input=smiles_or_name, top_n=5)

            # 11 & 12. SAR & Lead Optimization
            if tracker:
                tracker.update_step("Executing SAR & Lead Optimization", 90)
            lead_opt_res = optimize_lead(smiles=smiles, target_symbol=target_symbol, top_n=5)

            # AI Recommendations
            t_rec0 = time.time()
            recommendations = RecommendationEngine.generate_recommendations(
                descriptors=descriptors,
                druglikeness=druglikeness,
                admet=admet_res,
                docking=docking_res,
                affinity=affinity_res,
                screening=screening_res,
                lead_opt=lead_opt_res,
            )
            RECOMMENDATION_LATENCY.observe(time.time() - t_rec0)

            # Human-Readable Explanations
            explanations = ExplanationEngine.generate_explanations(
                descriptors=descriptors,
                druglikeness=druglikeness,
                admet=admet_res,
                affinity=affinity_res,
                docking=docking_res,
                kg_stats=kg_stats,
                repurposing=repurposing_res,
            )

            # 13. Research Workspace Storage
            if tracker:
                tracker.update_step("Storing Research Workspace Record", 95)
            default_proj = global_project_manager.list_projects()[0]
            default_proj.compounds.append(smiles)
            default_proj.experiment_ids.append(workflow_id)

            # 14. Scientific Report Generation
            if tracker:
                tracker.update_step("Generating Scientific Publication Report", 99)
            report = ReportBuilder.build_report(
                smiles=smiles, title=f"Copilot Master Analysis: {smiles_or_name}"
            )

            elapsed = round(time.time() - t0, 3)

            WORKFLOW_SUCCESS.inc()
            WORKFLOW_DURATION.observe(elapsed)
            COPILOT_LATENCY.observe(elapsed)

            if tracker:
                tracker.mark_completed()

            result = {
                "workflow_id": workflow_id,
                "input_query": smiles_or_name,
                "resolved_smiles": smiles,
                "descriptors": descriptors,
                "molecular_intelligence": mol_intel,
                "admet": admet_res,
                "binding_affinity": affinity_res,
                "virtual_screening": screening_res,
                "docking": docking_res,
                "knowledge_graph": kg_stats,
                "repurposing": repurposing_res,
                "lead_optimization": lead_opt_res,
                "recommendations": recommendations,
                "explanations": explanations,
                "unified_report": report,
                "execution_time_seconds": elapsed,
                "status": "Completed",
            }

            log_structured(
                logger,
                20,
                "Copilot master workflow completed",
                workflow_id=workflow_id,
                elapsed=elapsed,
            )
            return result

        except Exception as e:
            WORKFLOW_FAILURE.inc()
            if tracker:
                tracker.mark_failed(str(e))
            logger.error(f"Copilot master workflow failed: {e}")
            raise e


# Global CopilotOrchestrator instance
global_copilot_orchestrator = CopilotOrchestrator()

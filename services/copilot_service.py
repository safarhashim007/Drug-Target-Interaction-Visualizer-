"""
Copilot Service Layer wrapping orchestrator, task manager, and reasoning engines.
"""

from __future__ import annotations

import threading
import uuid
from typing import Any, Dict, List, Optional

from copilot.explanation_engine import ExplanationEngine
from copilot.orchestrator import global_copilot_orchestrator
from copilot.reasoning import ResearchAssistantReasoning
from copilot.recommendation_engine import RecommendationEngine
from copilot.task_manager import global_task_manager
from copilot.workflow_engine import WorkflowTracker


def run_copilot_workflow(
    smiles_or_name: str,
    target_symbol: str = "EGFR",
    async_mode: bool = False,
) -> Dict[str, Any]:
    """Execute Copilot master workflow synchronously or asynchronously."""
    workflow_id = f"wf_{uuid.uuid4().hex[:8]}"
    tracker = WorkflowTracker(workflow_id=workflow_id, input_query=smiles_or_name)
    global_task_manager.register_task(tracker)

    if async_mode:

        def _bg_run() -> None:
            try:
                res = global_copilot_orchestrator.run_master_workflow(
                    smiles_or_name=smiles_or_name,
                    target_symbol=target_symbol,
                    tracker=tracker,
                )
                global_task_manager.store_result(workflow_id, res)
            except Exception as e:
                tracker.mark_failed(str(e))

        t = threading.Thread(target=_bg_run, daemon=True)
        t.start()
        return tracker.to_dict()

    # Synchronous execution
    res = global_copilot_orchestrator.run_master_workflow(
        smiles_or_name=smiles_or_name,
        target_symbol=target_symbol,
        tracker=tracker,
    )
    from typing import cast

    global_task_manager.store_result(workflow_id, res)
    return cast(Dict[str, Any], res)


def get_workflow_status(workflow_id: str) -> Optional[Dict[str, Any]]:
    """Retrieve execution progress/status by workflow ID."""
    status = global_task_manager.get_status(workflow_id)
    if status is not None:
        res = global_task_manager.get_result(workflow_id)
        if res:
            status["result"] = res
    return status


def get_workflow_history() -> List[Dict[str, Any]]:
    """Retrieve history of all Copilot workflow executions."""
    return global_task_manager.list_history()


def explain_results(context_results: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Generate structured explanations for workflow results."""
    return ExplanationEngine.generate_explanations(
        descriptors=context_results.get("descriptors", {}),
        druglikeness=context_results.get("molecular_intelligence", {}).get("drug_likeness", {}),
        admet=context_results.get("admet", {}),
        affinity=context_results.get("binding_affinity", {}),
        docking=context_results.get("docking", {}),
        kg_stats=context_results.get("knowledge_graph", {}),
        repurposing=context_results.get("repurposing", {}),
    )


def recommend_optimizations(context_results: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Generate recommendations for workflow results."""
    return RecommendationEngine.generate_recommendations(
        descriptors=context_results.get("descriptors", {}),
        druglikeness=context_results.get("molecular_intelligence", {}).get("drug_likeness", {}),
        admet=context_results.get("admet", {}),
        docking=context_results.get("docking", {}),
        affinity=context_results.get("binding_affinity", {}),
        screening=context_results.get("virtual_screening", {}),
        lead_opt=context_results.get("lead_optimization", {}),
    )


def ask_assistant(question: str, context_results: Dict[str, Any]) -> Dict[str, Any]:
    """Answer natural language research query using context results."""
    return ResearchAssistantReasoning.answer_question(
        question=question, context_results=context_results
    )

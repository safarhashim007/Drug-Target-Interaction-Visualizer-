export type CandidatePriority = 'HIGH' | 'MODERATE' | 'LOW' | 'NOT_PRIORITIZED';

export interface ComponentScoreItem {
  name: string;
  raw_value: any;
  normalized_score: number;
  weight: number;
  weighted_contribution: number;
  status: string;
  unit?: string | null;
}

export interface PenaltyItem {
  category: string;
  reason: string;
  deduction: number;
  severity: 'Critical' | 'Moderate' | 'Minor';
}

export type DecisionAction =
  | 'ADVANCE_TO_IN_VITRO'
  | 'OPTIMIZE_PHARMACOKINETICS'
  | 'STRUCTURAL_MODIFICATION_REQUIRED'
  | 'COUNTER_SCREEN_SELECTIVITY'
  | 'DEPENALIZE_AND_DISCARD';

export type DecisionStatus = 'RECOMMENDED' | 'QUALIFIED' | 'CAUTION' | 'REJECT';

export interface ScientificDecisionData {
  action: DecisionAction;
  action_label: string;
  status: DecisionStatus;
  executive_summary: string;
  key_strengths: string[];
  critical_liabilities: string[];
  actionable_recommendations: string[];
  mechanistic_rationale: string;
  synthetic_accessibility_note?: string | null;
}

export interface MIISScoreData {
  version: string;
  score: number;
  raw_score: number;
  confidence: number;
  priority: CandidatePriority;
  priority_label: string;
  total_penalty_deduction: number;
  components: {
    binding_affinity: ComponentScoreItem;
    docking_quality: ComponentScoreItem;
    admet_safety: ComponentScoreItem;
    drug_likeness: ComponentScoreItem;
    target_confidence: ComponentScoreItem;
    target_specificity?: ComponentScoreItem;
  };
  penalties: PenaltyItem[];
  explanations: string[];
  compound_smiles?: string;
  compound_name?: string;
  target_symbol?: string;
  target_class?: string;
  engagement_gate_passed?: boolean;
  engagement_score?: number;
  quality_score?: number;
  gating_factor?: number;
  msi_result?: any;
  applicability_domain?: any;
  cross_modal_agreement?: any;
  evidence_quality?: any;
  specificity_score?: number;
  concordance_factor?: number;
  decision?: ScientificDecisionData | null;
  disclaimer: string;
}

export interface PrioritizedCandidateItem {
  rank: number;
  compound_name: string;
  compound_smiles: string;
  target_symbol: string;
  score: number;
  confidence: number;
  priority: CandidatePriority;
  priority_label: string;
  affinity_normalized: number;
  docking_normalized: number;
  admet_normalized: number;
  druglikeness_normalized: number;
  target_confidence_normalized: number;
  total_penalties: number;
  summary_explanation: string;
  details: MIISScoreData;
}

export interface PrioritizationResponse {
  target: string;
  total_candidates: number;
  prioritized_candidates: PrioritizedCandidateItem[];
  top_candidate: PrioritizedCandidateItem | null;
  version: string;
  disclaimer: string;
}

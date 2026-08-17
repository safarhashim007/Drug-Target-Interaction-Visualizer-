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

// API Types for Drug-Target Interaction Visualizer

export interface Descriptors {
  mw: number;
  logp: number;
  tpsa: number;
  hbd: number;
  hba: number;
  rot_bonds: number;
  aromatic_rings?: number;
  frac_csp3?: number;
  heavy_atoms?: number;
  ring_count?: number;
}

export interface DrugLikeness {
  lipinski: { passes: boolean; violations: number };
  veber?: { passes: boolean; violations: number };
  ghose?: { passes: boolean; violations: number };
  qed: number;
}

export interface SimilarCompound {
  name: string;
  smiles?: string;
  similarity: number;
  mw?: number;
  logp?: number;
}

export interface MolecularIntelligenceResponse {
  descriptors: Descriptors;
  drug_likeness: DrugLikeness;
  functional_groups: string[];
  similar_compounds: SimilarCompound[];
  ai_summary: string;
}

export interface ADMETPrediction {
  value?: any;
  logs?: number;
  prediction?: string;
  percentage?: number;
  unit?: string;
  classification: string;
  model_type?: string;
  confidence: number;
}

export interface ADMETResponse {
  predictions: {
    solubility: ADMETPrediction;
    bbb: ADMETPrediction;
    hia: ADMETPrediction;
    ames: ADMETPrediction;
    herg: ADMETPrediction;
    bioavailability: ADMETPrediction;
  };
  summary: string;
  provenance?: {
    status: string;
    artifacts: Record<string, {
      artifact_loaded: boolean;
      method: string;
      data_origin: string;
      validation_status: string;
    }>;
    limitations: string[];
  };
}

export interface AffinityResponse {
  protein: {
    symbol: string;
    name: string;
    uniprot_id: string;
    family: string;
  };
  molecule: {
    smiles: string;
    mw: number;
    logp: number;
  };
  interaction: {
    feature_vector_dim: number;
    hydrophobic_match: boolean;
    charge_complementarity: boolean;
  };
  prediction: {
    affinity_pkd: number;
    binding_probability: number;
    classification: string;
    model_type: string;
    confidence: number;
  };
  summary: string;
}

export interface TargetHit {
  rank: number;
  symbol: string;
  full_name: string;
  uniprot_id: string;
  family: string;
  disease?: string;
  affinity: number;
  probability: number;
  classification: string;
}

export interface ScreeningResponse {
  smiles: string;
  top_targets: TargetHit[];
  polypharmacology_summary: string;
  total_screened: number;
}

export interface DockingResponse {
  smiles: string;
  target: {
    symbol: string;
    pdb_id: string;
  };
  docking: {
    engine: string;
    placeholder: boolean;
    best_pose: {
      binding_energy_kcal: number;
      rmsd_lb: number;
      rmsd_ub: number;
    };
    binding_site: {
      center_x: number;
      center_y: number;
      center_z: number;
    };
  };
  pose_analysis: {
    hydrogen_bonds?: Array<{ residue: string; distance_angstrom: number }>;
  };
  summary: string;
}

export interface KnowledgeGraphStats {
  total_nodes?: number;
  nodes?: number;
  total_edges?: number;
  edges?: number;
  node_type_counts?: Record<string, number>;
  node_breakdown?: Record<string, number>;
  graph_version?: string;
  version?: string;
  graph_engine?: string;
  engine?: string;
}

export interface RepurposingResponse {
  drug: {
    name: string;
    smiles: string;
    mechanism: string;
    approved: boolean;
  };
  candidate_diseases: Array<{
    rank: number;
    name: string;
    ontology_id: string;
    confidence: number;
    evidence_score: number;
    targets: string[];
    pathways: string[];
  }>;
  summary: string;
}

export interface SARResponse {
  query_smiles: string;
  reference_count: number;
  activity_cliffs: Array<{
    name_b: string;
    tanimoto_similarity: number;
    pkd_delta: number;
    cliff_type: string;
  }>;
  sar_trends: Array<{
    descriptor: string;
    trend_direction: string;
    correlation_pearson: number;
    interpretation: string;
  }>;
  optimization_vectors: string[];
  summary: string;

}

export interface LeadOptResponse {
  baseline: {
    smiles: string;
    total_score: number;
    classification: string;
  };
  candidates: Array<{
    rank: number;
    smiles: string;
    transformation: string;
    total_score: number;
    delta_score: number;
    pareto_optimal: boolean;
  }>;
  recommendations: Array<{
    category: string;
    priority: string;
    issue: string;
    recommendation: string;
    rationale: string;
    expected_impact: string;
    implementation_examples: string[];
  }>;
  summary: string;
}

export interface BioisostereResponse {
  query_smiles: string;
  detected_groups: string[];
  suggestions: Array<{
    original_group: string;
    replacement: string;
    category: string;
    expected_potency_impact: string;
    expected_logp_delta: number;
    confidence: number;
    rationale: string;
  }>;
  summary: string;
}

export interface ResearchReportAdmetInsight {
  label: string;
  status: 'good' | 'warning' | 'alert';
  text: string;
}

export interface ResearchReportData {
  compoundOverview: {
    compound: string;
    target: string;
    smiles: string;
    formula?: string;
    cid?: string;
  };
  molecularProfile: {
    mw: string | number;
    logp: string | number;
    tpsa: string | number;
    hbd: string | number;
    hba: string | number;
    rotBonds: string | number;
    lipinskiPass: boolean;
    violations: number;
  };
  interactionAnalysis: {
    pkd?: number | string;
    affinityScore?: string;
    classification?: string;
    bindingProbability?: number;
    aiSummary: string;
  };
  admetInsights: ResearchReportAdmetInsight[];
  recommendation: string;
  summary: string;
  generatedAt: string;
}

export interface ReportState {
  status: 'idle' | 'generating' | 'completed' | 'error';
  data: ResearchReportData | null;
  error?: string | null;
}

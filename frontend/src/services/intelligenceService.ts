import apiClient from '@/services/apiClient';
import { MIISScoreData, PrioritizationResponse } from '@/types/intelligence';

export interface ScoreCalculationRequest {
  smiles?: string;
  compound?: string;
  name?: string;
  target?: string;
  target_symbol?: string;
  scoring_version?: string;
  analysis_results?: any;
  affinity_data?: any;
  docking_data?: any;
  admet_data?: any;
  descriptors?: any;
  druglikeness?: any;
}

export interface PrioritizeRequest {
  target?: string;
  scoring_version?: string;
  candidates: Array<{
    name?: string;
    smiles: string;
    analysis_results?: any;
    [key: string]: any;
  }>;
}

/**
 * Request standardized MIIS intelligence score from the computational backend.
 */
export const calculateMIISScore = async (
  payload: ScoreCalculationRequest
): Promise<MIISScoreData> => {
  return apiClient.post('/intelligence/score', {
    scoring_version: 'MIIS-1.1',
    ...payload,
  });
};

/**
 * Rank and prioritize a batch of candidate molecules against a target protein.
 */
export const prioritizeCandidates = async (
  payload: PrioritizeRequest
): Promise<PrioritizationResponse> => {
  return apiClient.post('/intelligence/prioritize', {
    scoring_version: 'MIIS-1.1',
    ...payload,
  });
};

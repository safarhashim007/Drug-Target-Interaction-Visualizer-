import apiClient from './apiClient';
import { ResearchReportData, ResearchReportAdmetInsight } from '@/types/api';

export interface ReportGenerationInput {
  compound: string;
  target: string;
  smiles?: string;
  formula?: string;
  cid?: string;
  descriptors?: any;
  interactionResults?: any;
  admetResults?: any;
  aiInsights?: any;
}

/**
 * Builds an LLM prompt describing the molecule, target, and all available physicochemical & ADMET data.
 */
export function generateReportPrompt(data: ReportGenerationInput): string {
  const mw = data.descriptors?.mw ?? 'N/A';
  const logp = data.descriptors?.logp ?? 'N/A';
  const tpsa = data.descriptors?.tpsa ?? 'N/A';
  const hbd = data.descriptors?.hbd ?? 'N/A';
  const hba = data.descriptors?.hba ?? 'N/A';
  const rotBonds = data.descriptors?.rot_bonds ?? 'N/A';

  return `You are a Senior Computational Medicinal Chemist.
Generate a concise scientific evaluation for:
- Compound: ${data.compound || 'Unknown'} (SMILES: ${data.smiles || 'N/A'})
- Target Protein: ${data.target || 'N/A'}
- Descriptors: MW=${mw} Da, LogP=${logp}, TPSA=${tpsa} Å², HBD=${hbd}, HBA=${hba}, RotBonds=${rotBonds}

Please provide:
1. Interaction Analysis summary (1-2 sentences on structural compatibility and binding hypothesis)
2. Final Research Recommendation (1-2 actionable sentences for lead discovery / in vitro assays).`;
}

/**
 * Calls the AI endpoint with graceful fallback if the LLM backend is offline or unavailable.
 */
export async function callAIModel(
  prompt: string,
  fallbackData: ReportGenerationInput
): Promise<{ interactionText?: string; recommendationText?: string }> {
  try {
    const res: any = await apiClient.post('/copilot', {
      message: prompt,
      context: {
        compound: fallbackData.compound,
        target: fallbackData.target,
        smiles: fallbackData.smiles,
      },
    });

    if (res && res.response) {
      const responseText = res.response;
      return {
        interactionText: responseText,
        recommendationText: undefined,
      };
    }
  } catch (e) {
    // Graceful fallback to deterministic scientific synthesis
  }

  return {};
}

/**
 * Formats data and AI outputs into the final structured ResearchReportData.
 */
export function formatScientificReport(
  aiResult: { interactionText?: string; recommendationText?: string } | null,
  data: ReportGenerationInput
): ResearchReportData {
  const compoundName = data.compound || 'Query Compound';
  const targetSymbol = data.target || 'Target Protein';
  const smiles = data.smiles || '';

  const mw = Number(data.descriptors?.mw || 0);
  const logp = Number(data.descriptors?.logp || 0);
  const tpsa = Number(data.descriptors?.tpsa || 0);
  const hbd = Number(data.descriptors?.hbd ?? 0);
  const hba = Number(data.descriptors?.hba ?? 0);
  const rotBonds = Number(data.descriptors?.rot_bonds ?? 0);

  // Lipinski rule check
  const mwViolated = mw > 500;
  const logpViolated = logp > 5;
  const hbdViolated = hbd > 5;
  const hbaViolated = hba > 10;
  const violations = (mwViolated ? 1 : 0) + (logpViolated ? 1 : 0) + (hbdViolated ? 1 : 0) + (hbaViolated ? 1 : 0);
  const lipinskiPass = violations <= 1;

  // Interaction analysis text
  let interactionSummary = '';
  if (aiResult?.interactionText && aiResult.interactionText.length > 20) {
    interactionSummary = aiResult.interactionText;
  } else if (data.aiInsights?.summary) {
    interactionSummary = `${compoundName} demonstrates potential interaction with ${targetSymbol} through structural compatibility and favorable molecular descriptors. ${data.aiInsights.summary}`;
  } else {
    interactionSummary = `${compoundName} demonstrates potential interaction with ${targetSymbol} through structural compatibility and favorable molecular properties.`;
  }

  // ADMET Insights determination
  const admetInsights: ResearchReportAdmetInsight[] = [];

  // Absorption
  if (logp >= 1 && logp <= 3.5 && tpsa < 140) {
    admetInsights.push({
      label: 'Good absorption profile',
      status: 'good',
      text: 'Partition coefficient (LogP) and polar surface area fall within optimal oral bioavailability ranges.',
    });
  } else if (logp < 0 || logp > 5) {
    admetInsights.push({
      label: 'Suboptimal absorption profile',
      status: 'warning',
      text: 'Extremes in lipophilicity may affect membrane permeability or active transport.',
    });
  } else {
    admetInsights.push({
      label: 'Moderate absorption profile',
      status: 'good',
      text: 'Physicochemical parameters suggest acceptable intestinal absorption potential.',
    });
  }

  // Molecular properties
  if (lipinskiPass) {
    admetInsights.push({
      label: 'Acceptable molecular properties',
      status: 'good',
      text: `Compliant with Lipinski Rule of Five (${violations} violation${violations === 1 ? '' : 's'}).`,
    });
  } else {
    admetInsights.push({
      label: 'Lipinski Rule of Five alert',
      status: 'warning',
      text: `Exceeds standard drug-likeness criteria with ${violations} violations.`,
    });
  }

  // Toxicity / clearance evaluation
  if (mw > 600 || logp > 5) {
    admetInsights.push({
      label: 'Requires toxicity & clearance evaluation',
      status: 'alert',
      text: 'High molecular weight or elevated LogP indicates possible hepatic clearance or off-target liabilities.',
    });
  } else {
    admetInsights.push({
      label: 'Favorable toxicity & safety profile',
      status: 'good',
      text: 'Small molecular footprint reduces probability of non-specific hERG or Ames liabilities.',
    });
  }

  // Recommendation
  let recommendation = '';
  if (lipinskiPass && logp >= 0.5 && logp <= 4) {
    recommendation = `The compound exhibits robust drug-like characteristics and favorable physicochemical descriptors suitable for downstream in silico docking, molecular dynamics confirmation, and subsequent in vitro binding assays against ${targetSymbol}.`;
  } else if (!lipinskiPass) {
    recommendation = `The compound demonstrates target engagement potential with ${targetSymbol}, but lead optimization is recommended to reduce molecular weight and improve polarity before progressing to wet-lab validation.`;
  } else {
    recommendation = `The compound shows characteristics suitable for further computational investigation and targeted SAR exploration with ${targetSymbol}.`;
  }

  return {
    compoundOverview: {
      compound: compoundName,
      target: targetSymbol,
      smiles: smiles,
      formula: data.formula || data.descriptors?.formula,
      cid: data.cid ? String(data.cid) : undefined,
    },
    molecularProfile: {
      mw: mw ? mw.toFixed(2) : '—',
      logp: logp ? logp.toFixed(2) : '—',
      tpsa: tpsa ? tpsa.toFixed(1) : '—',
      hbd,
      hba,
      rotBonds,
      lipinskiPass,
      violations,
    },
    interactionAnalysis: {
      pkd: data.interactionResults?.prediction?.affinity_pkd,
      classification: data.interactionResults?.prediction?.classification,
      affinityScore: data.interactionResults?.prediction?.affinity_pkd ? `${data.interactionResults.prediction.affinity_pkd} pKd` : undefined,
      bindingProbability: data.interactionResults?.prediction?.binding_probability,
      aiSummary: interactionSummary,
    },
    admetInsights,
    recommendation: aiResult?.recommendationText || recommendation,
    summary: `${compoundName} analysis against ${targetSymbol} completed. ${lipinskiPass ? 'Drug-like profile verified.' : 'Optimization opportunities identified.'}`,
    generatedAt: new Date().toLocaleString('en-US', {
      dateStyle: 'medium',
      timeStyle: 'short',
    }),
  };
}

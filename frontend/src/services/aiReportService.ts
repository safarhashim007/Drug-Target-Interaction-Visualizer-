import type { ResearchReportData } from '@/types/api';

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

export const REPORT_METHOD = 'RDKit-calculated descriptors and a Lipinski rule screen. Compound name, formula and CID are supplied by the analysis response; source identity is not independently verified by this report.';
export const REPORT_LIMITATIONS = 'Research beta. No experimental binding, toxicity, safety or bioavailability conclusion is established. The separate BindingDB pKi research model is not used in this report. Native docking and molecular dynamics validation are not performed.';

export function formatScientificReport(
  _aiResult: { interactionText?: string; recommendationText?: string } | null,
  data: ReportGenerationInput
): ResearchReportData {
  const raw = data.descriptors ?? {};
  const keys = ['mw', 'logp', 'tpsa', 'hbd', 'hba', 'rot_bonds'];
  if (!keys.every(key => typeof raw[key] === 'number' && Number.isFinite(raw[key]))) {
    throw new Error('Complete numeric molecular descriptors are required. Run compound analysis again.');
  }
  const { mw, logp, tpsa, hbd, hba, rot_bonds: rotBonds } = raw;
  const violations = Number(mw > 500) + Number(logp > 5) + Number(hbd > 5) + Number(hba > 10);
  return {
    compoundOverview: {
      compound: data.compound || 'Query compound',
      target: data.target || 'Not specified',
      smiles: data.smiles || '',
      formula: data.formula || raw.formula,
      cid: data.cid ? String(data.cid) : undefined,
    },
    molecularProfile: {
      mw: mw.toFixed(2), logp: logp.toFixed(2), tpsa: tpsa.toFixed(1),
      hbd, hba, rotBonds, violations, lipinskiPass: violations <= 1,
    },
    interactionAnalysis: {
      aiSummary: 'Target supplied for exploratory context only. Molecular descriptors alone do not establish target engagement, binding affinity or a binding mechanism.',
    },
    admetInsights: [
      { label: 'Absorption unverified', status: 'warning', text: 'LogP and TPSA are calculated descriptors. They do not establish measured absorption or oral bioavailability.' },
      { label: 'Lipinski rule screen', status: violations <= 1 ? 'good' : 'warning', text: violations + ' rule violation(s). Rule compliance does not demonstrate efficacy, safety or clinical suitability.' },
      { label: 'Toxicity and clearance unverified', status: 'warning', text: 'This report does not establish hERG, Ames, hepatic clearance or toxicity outcomes. Molecular size is not a safety test.' },
    ],
    recommendation: 'Review structure identity and available assay evidence with a qualified researcher before designing further studies. No candidate advancement is justified by these descriptors alone.',
    summary: REPORT_METHOD + ' ' + REPORT_LIMITATIONS,
    generatedAt: new Date().toISOString(),
  };
}

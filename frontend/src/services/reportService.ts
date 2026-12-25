import type { ResearchReportData } from '@/types/api';
import { formatScientificReport, REPORT_METHOD, REPORT_LIMITATIONS } from './aiReportService';
import type { ReportGenerationInput } from './aiReportService';

export type ReportType = 'basic' | 'scientific' | 'publication';
export type ReportStageCallback = (stageIndex: number, stageName: string) => void;
export const REPORT_STAGES = ['Checking descriptors', 'Recording methods and limitations', 'Preparing report'];

export async function generateResearchReport(data: ReportGenerationInput, onStageChange?: ReportStageCallback): Promise<ResearchReportData> {
  onStageChange?.(0, REPORT_STAGES[0]);
  const report = formatScientificReport(null, data);
  onStageChange?.(2, REPORT_STAGES[2]);
  return report;
}

const title = (type: ReportType) => type === 'basic' ? 'Research summary' : type === 'publication' ? 'Structured research note' : 'Scientific research report';
export function formatReportAsMarkdown(report: ResearchReportData, type: ReportType = 'scientific'): string {
  const c = report.compoundOverview;
  const m = report.molecularProfile;
  return [
    '# Molevia AI — ' + title(type),
    'Compound: ' + c.compound + ' | Target context: ' + c.target,
    'Generated: ' + report.generatedAt,
    'SMILES: ' + c.smiles,
    'Formula: ' + (c.formula ?? 'Not supplied') + ' | PubChem CID: ' + (c.cid ?? 'Not supplied'),
    '## Calculated molecular profile',
    '| Descriptor | Calculated value |',
    '| --- | --- |',
    ...[['Molecular weight (g/mol)', m.mw], ['LogP', m.logp], ['TPSA (Å²)', m.tpsa], ['H-bond donors', m.hbd], ['H-bond acceptors', m.hba], ['Rotatable bonds', m.rotBonds], ['Lipinski violations', m.violations]].map(([k,v]) => '| ' + k + ' | ' + v + ' |'),
    '## Target evidence',
    report.interactionAnalysis.aiSummary,
    '## Screening observations',
    ...report.admetInsights.map(a => '- ' + a.label + ': ' + a.text),
    '## Research next step',
    report.recommendation,
    '## Methods, sources and limitations',
    REPORT_METHOD, REPORT_LIMITATIONS,
    'Method reference: https://www.rdkit.org — cited for descriptor calculation, not experimental validation.',
  ].join('\n');
}
export const formatBasicSummaryMarkdown = (r: ResearchReportData) => formatReportAsMarkdown(r, 'basic');
export const formatScientificReportMarkdown = (r: ResearchReportData) => formatReportAsMarkdown(r, 'scientific');
export const formatPublicationReportMarkdown = (r: ResearchReportData) => formatReportAsMarkdown(r, 'publication');

function escapeHtml(value: unknown): string {
  return String(value ?? '').replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]!));
}

export function formatReportAsHtml(report: ResearchReportData, type: ReportType = 'scientific'): string {
  const c = report.compoundOverview;
  const m = report.molecularProfile;
  const rows = [['Molecular weight (g/mol)', m.mw], ['LogP', m.logp], ['TPSA (Å²)', m.tpsa], ['H-bond donors', m.hbd], ['H-bond acceptors', m.hba], ['Rotatable bonds', m.rotBonds], ['Lipinski violations', m.violations]];
  return `<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Molevia AI — ${escapeHtml(c.compound)}</title>
<style>
@page { size: A4; margin: 14mm; }
body { font: 11px/1.4 Arial, sans-serif; color: #172b29; max-width: 760px; margin: 20px auto; }
h1 { font-size: 21px; border-bottom: 2px solid #137568; padding-bottom: 8px; }
h2 { font-size: 13px; margin: 14px 0 5px; break-after: avoid; }
p { margin: 5px 0; } code { overflow-wrap: anywhere; }
table { width: 100%; border-collapse: collapse; } td, th { padding: 4px 8px; border: 1px solid #dce6e3; text-align: left; }
tr, li { break-inside: avoid; } ul { padding-left: 18px; margin: 5px 0; }
.notice { background: #eff6f4; padding: 9px; } .print-help { color: #52645e; }
@media print { body { margin: 0; max-width: none; } .print-help { display: none; } }
</style></head><body>
<p class="print-help">Use Print → Save as PDF. Turn off browser headers and footers to remove the date and page URL.</p>
<h1>Molevia AI — ${escapeHtml(title(type))}</h1>
<p><strong>Compound:</strong> ${escapeHtml(c.compound)} · <strong>Target context:</strong> ${escapeHtml(c.target)}</p>
<p>Generated: ${escapeHtml(report.generatedAt)}</p>
<p>SMILES: <code>${escapeHtml(c.smiles)}</code></p>
<p>Formula: ${escapeHtml(c.formula ?? 'Not supplied')} · PubChem CID: ${escapeHtml(c.cid ?? 'Not supplied')}</p>
<h2>Calculated molecular profile</h2><table><thead><tr><th>Descriptor</th><th>Calculated value</th></tr></thead><tbody>
${rows.map(([k,v]) => '<tr><td>' + escapeHtml(k) + '</td><td>' + escapeHtml(v) + '</td></tr>').join('')}</tbody></table>
<h2>Target evidence</h2><p>${escapeHtml(report.interactionAnalysis.aiSummary)}</p>
<h2>Screening observations</h2><ul>${report.admetInsights.map(a => '<li><strong>' + escapeHtml(a.label) + ':</strong> ' + escapeHtml(a.text) + '</li>').join('')}</ul>
<h2>Research next step</h2><p>${escapeHtml(report.recommendation)}</p>
<h2>Methods, sources and limitations</h2><p>${escapeHtml(REPORT_METHOD)}</p><p class="notice">${escapeHtml(REPORT_LIMITATIONS)}</p>
<p>Method reference: https://www.rdkit.org (descriptor calculation).</p>
</body></html>`;
}

export function exportReportToPrintableWindow(report: ResearchReportData, type: ReportType = 'scientific'): void {
  const output = window.open('', '_blank');
  if (!output) throw new Error('Allow pop-ups to print the research report.');
  output.document.open();
  output.document.write(formatReportAsHtml(report, type));
  output.document.close();
  output.focus();
  output.print();
}

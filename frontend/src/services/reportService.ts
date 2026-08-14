import { ResearchReportData } from '@/types/api';
import {
  generateReportPrompt,
  callAIModel,
  formatScientificReport,
  ReportGenerationInput,
} from './aiReportService';

export type ReportStageCallback = (stageIndex: number, stageName: string) => void;

export const REPORT_STAGES = [
  'Processing molecular data',
  'Interpreting target interaction',
  'Evaluating ADMET profile',
  'Writing research summary',
];

/**
 * Generates an AI-powered structured scientific report with stage notifications.
 */
export async function generateResearchReport(
  analysisData: ReportGenerationInput,
  onStageChange?: ReportStageCallback
): Promise<ResearchReportData> {
  // Stage 1: Processing molecular data
  if (onStageChange) onStageChange(0, REPORT_STAGES[0]);
  await new Promise((r) => setTimeout(r, 250));

  // Stage 2: Interpreting target interaction
  if (onStageChange) onStageChange(1, REPORT_STAGES[1]);
  const prompt = generateReportPrompt(analysisData);
  await new Promise((r) => setTimeout(r, 250));

  // Stage 3: Evaluating ADMET profile
  if (onStageChange) onStageChange(2, REPORT_STAGES[2]);
  const aiResult = await callAIModel(prompt, analysisData);
  await new Promise((r) => setTimeout(r, 250));

  // Stage 4: Writing research summary
  if (onStageChange) onStageChange(3, REPORT_STAGES[3]);
  const finalReport = formatScientificReport(aiResult, analysisData);
  await new Promise((r) => setTimeout(r, 200));

  return finalReport;
}

/**
 * Converts a ResearchReportData object into a formatted Markdown document for copying or export.
 */
export function formatReportAsMarkdown(report: ResearchReportData): string {
  const { compoundOverview, molecularProfile, interactionAnalysis, admetInsights, recommendation, generatedAt } = report;

  const admetList = admetInsights
    .map((item) => {
      const icon = item.status === 'good' ? '✓' : item.status === 'warning' ? '⚠' : '✖';
      return `- ${icon} **${item.label}**: ${item.text}`;
    })
    .join('\n');

  return `# DTIV Scientific Research Report

**Generated:** ${generatedAt}  
**Platform:** Drug-Target Interaction Visualizer (DTIV v1.0.0)

---

## 1. Compound Overview
- **Compound:** ${compoundOverview.compound}
- **Target Protein:** ${compoundOverview.target}
- **SMILES:** \`${compoundOverview.smiles || 'N/A'}\`
${compoundOverview.formula ? `- **Chemical Formula:** ${compoundOverview.formula}` : ''}
${compoundOverview.cid ? `- **PubChem CID:** ${compoundOverview.cid}` : ''}

---

## 2. Molecular Profile
| Property | Value | Standard Range |
| :--- | :--- | :--- |
| **Molecular Weight** | ${molecularProfile.mw} g/mol | ≤ 500 Da |
| **LogP (Lipophilicity)** | ${molecularProfile.logp} | -0.4 to 5.6 |
| **TPSA** | ${molecularProfile.tpsa} Å² | ≤ 140 Å² |
| **H-Bond Donors** | ${molecularProfile.hbd} | ≤ 5 |
| **H-Bond Acceptors** | ${molecularProfile.hba} | ≤ 10 |
| **Rotatable Bonds** | ${molecularProfile.rotBonds} | ≤ 10 |
| **Lipinski Rule of 5** | ${molecularProfile.lipinskiPass ? 'PASS' : 'FAIL'} (${molecularProfile.violations} violations) | ≤ 1 violation |

---

## 3. Interaction Analysis
${interactionAnalysis.affinityScore ? `**Predicted Affinity:** ${interactionAnalysis.affinityScore} (${interactionAnalysis.classification || 'Active'})\n\n` : ''}
${interactionAnalysis.bindingProbability ? `**Binding Probability:** ${(interactionAnalysis.bindingProbability * 100).toFixed(0)}%\n\n` : ''}
**AI Summary:**  
> "${interactionAnalysis.aiSummary}"

---

## 4. ADMET Insights
${admetList}

---

## 5. AI Research Recommendation
> "${recommendation}"

---
*Report generated automatically by DTIV AI Assistant.*
`;
}

/**
 * Triggers a browser print dialog with styled scientific report layout for PDF export.
 */
export function exportReportToPrintableWindow(report: ResearchReportData): void {
  const markdown = formatReportAsMarkdown(report);
  const printWindow = window.open('', '_blank');
  if (!printWindow) return;

  const htmlContent = `
<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8">
  <title>DTIV Research Report - ${report.compoundOverview.compound}</title>
  <style>
    body {
      font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
      line-height: 1.6;
      color: #111827;
      max-width: 800px;
      margin: 40px auto;
      padding: 0 20px;
    }
    h1 {
      font-size: 24px;
      color: #065f46;
      border-bottom: 2px solid #059669;
      padding-bottom: 8px;
      margin-bottom: 4px;
    }
    .meta {
      font-size: 12px;
      color: #6b7280;
      margin-bottom: 24px;
    }
    h2 {
      font-size: 16px;
      color: #111827;
      border-bottom: 1px solid #e5e7eb;
      padding-bottom: 4px;
      margin-top: 24px;
      text-transform: uppercase;
      letter-spacing: 0.05em;
    }
    table {
      width: 100%;
      border-collapse: collapse;
      margin: 12px 0;
      font-size: 13px;
    }
    th, td {
      border: 1px solid #e5e7eb;
      padding: 8px 12px;
      text-align: left;
    }
    th {
      background-color: #f9fafb;
      font-weight: 600;
    }
    blockquote {
      background-color: #f0fdf4;
      border-left: 4px solid #059669;
      margin: 12px 0;
      padding: 12px 16px;
      font-style: italic;
      color: #065f46;
      border-radius: 4px;
    }
    .badge-pass {
      color: #065f46;
      font-weight: 600;
    }
    .badge-fail {
      color: #991b1b;
      font-weight: 600;
    }
    ul {
      padding-left: 20px;
      margin: 8px 0;
    }
    li {
      margin-bottom: 6px;
      font-size: 13px;
    }
    .footer {
      margin-top: 40px;
      padding-top: 12px;
      border-top: 1px solid #e5e7eb;
      font-size: 11px;
      color: #9ca3af;
      text-align: center;
    }
    @media print {
      body {
        margin: 0;
        padding: 20px;
      }
    }
  </style>
</head>
<body>
  <h1>DTIV Scientific Research Report</h1>
  <div class="meta">
    <strong>Generated:</strong> ${report.generatedAt} | 
    <strong>Platform:</strong> Drug-Target Interaction Visualizer
  </div>

  <h2>1. Compound Overview</h2>
  <ul>
    <li><strong>Compound:</strong> ${report.compoundOverview.compound}</li>
    <li><strong>Target Protein:</strong> ${report.compoundOverview.target}</li>
    <li><strong>SMILES:</strong> <code>${report.compoundOverview.smiles || 'N/A'}</code></li>
    ${report.compoundOverview.formula ? `<li><strong>Formula:</strong> ${report.compoundOverview.formula}</li>` : ''}
    ${report.compoundOverview.cid ? `<li><strong>PubChem CID:</strong> ${report.compoundOverview.cid}</li>` : ''}
  </ul>

  <h2>2. Molecular Profile</h2>
  <table>
    <thead>
      <tr>
        <th>Property</th>
        <th>Calculated Value</th>
        <th>Standard Threshold</th>
      </tr>
    </thead>
    <tbody>
      <tr><td>Molecular Weight</td><td>${report.molecularProfile.mw} g/mol</td><td>≤ 500 Da</td></tr>
      <tr><td>LogP (Lipophilicity)</td><td>${report.molecularProfile.logp}</td><td>-0.4 to 5.6</td></tr>
      <tr><td>TPSA</td><td>${report.molecularProfile.tpsa} Å²</td><td>≤ 140 Å²</td></tr>
      <tr><td>H-Bond Donors</td><td>${report.molecularProfile.hbd}</td><td>≤ 5</td></tr>
      <tr><td>H-Bond Acceptors</td><td>${report.molecularProfile.hba}</td><td>≤ 10</td></tr>
      <tr><td>Rotatable Bonds</td><td>${report.molecularProfile.rotBonds}</td><td>≤ 10</td></tr>
      <tr><td>Lipinski Rule of 5</td><td class="${report.molecularProfile.lipinskiPass ? 'badge-pass' : 'badge-fail'}">${report.molecularProfile.lipinskiPass ? 'PASS' : 'FAIL'} (${report.molecularProfile.violations} violations)</td><td>≤ 1 violation</td></tr>
    </tbody>
  </table>

  <h2>3. Interaction Analysis</h2>
  ${report.interactionAnalysis.affinityScore ? `<p><strong>Predicted Affinity:</strong> ${report.interactionAnalysis.affinityScore}</p>` : ''}
  <blockquote>"${report.interactionAnalysis.aiSummary}"</blockquote>

  <h2>4. ADMET Insights</h2>
  <ul>
    ${report.admetInsights.map((a) => `<li><strong>${a.label}:</strong> ${a.text}</li>`).join('')}
  </ul>

  <h2>5. AI Research Recommendation</h2>
  <blockquote>"${report.recommendation}"</blockquote>

  <div class="footer">
    Drug-Target Interaction Visualizer (DTIV) • Academic & Preclinical Research Workspace
  </div>

  <script>
    window.onload = function() {
      window.print();
    };
  </script>
</body>
</html>
  `;

  printWindow.document.open();
  printWindow.document.write(htmlContent);
  printWindow.document.close();
}

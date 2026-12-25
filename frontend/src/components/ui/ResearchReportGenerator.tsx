import React, { useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { generateResearchReport, formatReportAsMarkdown, exportReportToPrintableWindow } from '@/services/reportService';
import type { ReportType } from '@/services/reportService';

interface ResearchReportGeneratorProps { analysisResult: any; targetProtein?: string; }

export const ResearchReportGenerator: React.FC<ResearchReportGeneratorProps> = ({ analysisResult, targetProtein }) => {
  const { report, setReport, targetInput, selectedReportType, setSelectedReportType } = useAppStore();
  const [notice, setNotice] = useState('');
  const generate = async () => {
    setReport({ status: 'generating', data: null, error: null });
    try {
      const data = await generateResearchReport({
        compound: analysisResult?.name || analysisResult?.pubchem?.name || 'Query compound',
        target: targetProtein || targetInput || 'Not specified',
        smiles: analysisResult?.smiles,
        formula: analysisResult?.formula || analysisResult?.descriptors?.formula,
        cid: analysisResult?.pubchem?.cid,
        descriptors: analysisResult?.descriptors || analysisResult,
      });
      setReport({ status: 'completed', data, error: null });
    } catch (error) {
      setReport({ status: 'error', data: null, error: error instanceof Error ? error.message : 'Report failed.' });
    }
  };
  const copy = async () => {
    if (!report.data) return;
    try { await navigator.clipboard.writeText(formatReportAsMarkdown(report.data, selectedReportType)); setNotice('Copied.'); }
    catch { setNotice('Copy failed. Please use the export options.'); }
  };
  const print = () => {
    if (!report.data) return;
    try { exportReportToPrintableWindow(report.data, selectedReportType); }
    catch (error) { setNotice(error instanceof Error ? error.message : 'Print failed.'); }
  };
  return <section className="glass-panel p-6 space-y-5" aria-label="Research report">
    <div className="flex flex-wrap items-center gap-3">
      <h2 className="text-lg font-semibold">Research report</h2>
      <button className="px-4 py-2 rounded-lg bg-emerald-700 text-white" onClick={generate} disabled={report.status === 'generating'}>
        {report.status === 'generating' ? 'Preparing…' : 'Generate / refresh report'}
      </button>
    </div>
    {report.error && <p role="alert">{report.error}</p>}
    {report.data && <>
      <div className="flex flex-wrap gap-3 items-center">
        <label>Format <select className="border rounded p-2" value={selectedReportType} onChange={event => setSelectedReportType(event.target.value as ReportType)}>
          <option value="basic">Summary</option><option value="scientific">Scientific report</option><option value="publication">Structured note</option>
        </select></label>
        <button className="border rounded px-4 py-2" onClick={copy}>Copy Markdown</button>
        <button className="border rounded px-4 py-2" onClick={print}>Export PDF</button>
      </div>
      <p className="text-xs text-gray-500">For PDF export, turn off Headers and footers in the browser print settings.</p>
      <pre className="whitespace-pre-wrap break-words font-sans text-sm leading-relaxed">{formatReportAsMarkdown(report.data, selectedReportType)}</pre>
    </>}
    {notice && <p role="status">{notice}</p>}
  </section>;
};

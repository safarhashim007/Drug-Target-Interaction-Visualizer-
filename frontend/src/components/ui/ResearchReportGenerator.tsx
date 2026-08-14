import React, { useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import {
  generateResearchReport,
  formatReportAsMarkdown,
  exportReportToPrintableWindow,
  REPORT_STAGES,
} from '@/services/reportService';
import {
  Sparkles,
  FileText,
  Download,
  Copy,
  CheckCircle2,
  AlertTriangle,
  XCircle,
  RefreshCw,
  Clock,
  Printer,
  ChevronRight,
  ShieldCheck,
  Check,
} from 'lucide-react';

interface ResearchReportGeneratorProps {
  analysisResult: any;
  targetProtein?: string;
}

export const ResearchReportGenerator: React.FC<ResearchReportGeneratorProps> = ({
  analysisResult,
  targetProtein,
}) => {
  const { report, setReport, targetInput } = useAppStore();
  const [currentStageIdx, setCurrentStageIdx] = useState<number>(0);
  const [copied, setCopied] = useState<boolean>(false);

  const activeTarget = targetProtein || targetInput || 'EGFR';
  const compoundName = analysisResult?.name || analysisResult?.pubchem?.name || 'Analyzed Compound';

  const handleGenerate = async () => {
    if (!analysisResult) return;

    setReport({ status: 'generating', data: null, error: null });
    setCurrentStageIdx(0);

    try {
      const inputData = {
        compound: compoundName,
        target: activeTarget,
        smiles: analysisResult.smiles,
        formula: analysisResult.formula || analysisResult.descriptors?.formula || analysisResult.pubchem?.formula,
        cid: analysisResult.pubchem?.cid,
        descriptors: analysisResult.descriptors || analysisResult,
        interactionResults: analysisResult.interaction || analysisResult.affinity,
        admetResults: analysisResult.admet,
        aiInsights: analysisResult.ai_insights,
      };

      const reportData = await generateResearchReport(inputData, (idx) => {
        setCurrentStageIdx(idx);
      });

      setReport({ status: 'completed', data: reportData, error: null });
    } catch (err: any) {
      setReport({
        status: 'error',
        data: null,
        error: err?.message || 'Unable to generate report. Please retry.',
      });
    }
  };

  const handleCopyMarkdown = () => {
    if (!report.data) return;
    const markdown = formatReportAsMarkdown(report.data);
    navigator.clipboard.writeText(markdown);
    setCopied(true);
    setTimeout(() => setCopied(false), 2000);
  };

  const handleExportPrint = () => {
    if (!report.data) return;
    exportReportToPrintableWindow(report.data);
  };

  // 1. Idle state - Card with "Generate AI Research Report" button
  if (report.status === 'idle' || (!report.data && report.status !== 'generating' && report.status !== 'error')) {
    return (
      <div className="bg-white border border-gray-200/70 rounded-xl p-6 transition-all hover:border-emerald-200/80 shadow-2xs">
        <div className="flex flex-col sm:flex-row sm:items-center sm:justify-between gap-4">
          <div className="space-y-1">
            <div className="flex items-center gap-2">
              <Sparkles className="w-4.5 h-4.5 text-emerald-700" />
              <h3 className="text-base font-semibold text-gray-900">AI Research Report</h3>
            </div>
            <p className="text-xs text-gray-500">
              Compound Analysis Summary & In Silico Medicinal Chemistry Evaluation
            </p>
          </div>

          <button
            onClick={handleGenerate}
            aria-label="Generate AI Research Report"
            className="inline-flex items-center justify-center gap-2 px-5 py-2.5 bg-emerald-700 hover:bg-emerald-800 text-white text-sm font-medium rounded-lg shadow-xs transition-all active:scale-[0.99] focus:outline-none focus:ring-2 focus:ring-emerald-600/30"
          >
            <Sparkles className="w-4 h-4" />
            <span>Generate AI Research Report</span>
          </button>
        </div>
      </div>
    );
  }

  // 2. Loading state with live progression stages
  if (report.status === 'generating') {
    return (
      <div
        className="bg-white border border-gray-200/70 rounded-xl p-6 space-y-6"
        aria-live="polite"
        aria-busy="true"
      >
        <div className="flex items-center gap-2.5 pb-2 border-b border-gray-100">
          <Sparkles className="w-5 h-5 text-emerald-600 animate-spin" />
          <div>
            <h3 className="text-sm font-semibold text-gray-900">Generating Scientific Report...</h3>
            <p className="text-xs text-gray-400">Synthesizing physicochemical properties and target interactions</p>
          </div>
        </div>

        <div className="space-y-3">
          {REPORT_STAGES.map((stage, idx) => {
            const isCompleted = idx < currentStageIdx;
            const isCurrent = idx === currentStageIdx;

            return (
              <div
                key={stage}
                className={`flex items-center gap-3 p-2.5 rounded-lg text-xs transition-colors ${
                  isCurrent
                    ? 'bg-emerald-50 text-emerald-900 font-medium'
                    : isCompleted
                    ? 'text-gray-700'
                    : 'text-gray-400'
                }`}
              >
                <div className="w-5 h-5 flex items-center justify-center shrink-0">
                  {isCompleted ? (
                    <CheckCircle2 className="w-4 h-4 text-emerald-600" />
                  ) : isCurrent ? (
                    <div className="w-2.5 h-2.5 rounded-full bg-emerald-600 animate-ping" />
                  ) : (
                    <div className="w-2 h-2 rounded-full bg-gray-300" />
                  )}
                </div>
                <span>{stage}</span>
              </div>
            );
          })}
        </div>
      </div>
    );
  }

  // 3. Error state with retry
  if (report.status === 'error') {
    return (
      <div className="bg-white border border-red-200 rounded-xl p-6 space-y-4" aria-live="polite">
        <div className="flex items-center gap-2.5 text-red-800">
          <XCircle className="w-5 h-5 text-red-600" />
          <h3 className="text-sm font-semibold">Report Generation Failed</h3>
        </div>
        <p className="text-xs text-red-600">
          {report.error || 'Unable to generate report. Please retry.'}
        </p>
        <button
          onClick={handleGenerate}
          aria-label="Retry generating AI Research Report"
          className="inline-flex items-center gap-2 px-4 py-2 bg-red-50 hover:bg-red-100 text-red-800 text-xs font-semibold rounded-lg border border-red-200 transition-colors focus:outline-none focus:ring-2 focus:ring-red-400/30"
        >
          <RefreshCw className="w-3.5 h-3.5" />
          <span>Retry</span>
        </button>
      </div>
    );
  }

  const data = report.data;
  if (!data) return null;

  return (
    <section
      aria-label="AI Research Report"
      className="bg-white border border-gray-200/80 rounded-xl p-6 sm:p-8 space-y-8 shadow-2xs"
    >
      {/* Header & Export Actions */}
      <div className="flex flex-col sm:flex-row sm:items-center sm:justify-between gap-4 pb-4 border-b border-gray-100">
        <div>
          <div className="flex items-center gap-2">
            <span className="px-2.5 py-0.5 rounded-full text-[10px] font-semibold bg-emerald-50 text-emerald-800 border border-emerald-200/80 uppercase tracking-wide">
              Scientific Evaluation
            </span>
            <span className="text-xs text-gray-400 flex items-center gap-1">
              <Clock className="w-3 h-3" /> {data.generatedAt}
            </span>
          </div>
          <h2 className="text-lg font-bold text-gray-900 tracking-tight mt-1">
            Research Report: {data.compoundOverview.compound}
          </h2>
        </div>

        <div className="flex items-center gap-2 self-start sm:self-auto">
          <button
            onClick={handleCopyMarkdown}
            aria-label="Copy report markdown to clipboard"
            className="inline-flex items-center gap-1.5 px-3 py-1.5 bg-white border border-gray-200 hover:bg-gray-50 text-gray-700 text-xs font-medium rounded-lg transition-colors focus:outline-none focus:ring-2 focus:ring-emerald-500/20"
          >
            {copied ? (
              <>
                <Check className="w-3.5 h-3.5 text-emerald-600" />
                <span className="text-emerald-700">Copied!</span>
              </>
            ) : (
              <>
                <Copy className="w-3.5 h-3.5 text-gray-500" />
                <span>Copy Report</span>
              </>
            )}
          </button>

          <button
            onClick={handleExportPrint}
            aria-label="Export report as PDF or Print"
            className="inline-flex items-center gap-1.5 px-3.5 py-1.5 bg-emerald-700 hover:bg-emerald-800 text-white text-xs font-medium rounded-lg transition-colors shadow-2xs focus:outline-none focus:ring-2 focus:ring-emerald-600/30"
          >
            <Printer className="w-3.5 h-3.5" />
            <span>Export PDF</span>
          </button>
        </div>
      </div>

      {/* 1. Compound Overview */}
      <div className="space-y-3">
        <h3 className="text-xs font-semibold text-gray-400 uppercase tracking-widest">
          Compound Overview
        </h3>
        <div className="grid grid-cols-1 sm:grid-cols-2 gap-4 bg-gray-50/70 border border-gray-100 rounded-lg p-4">
          <div>
            <p className="text-[11px] text-gray-500 font-medium">Compound Identifier</p>
            <p className="text-sm font-semibold text-gray-900 mt-0.5">{data.compoundOverview.compound}</p>
            {data.compoundOverview.smiles && (
              <p className="text-xs font-mono text-emerald-700 break-all mt-1">{data.compoundOverview.smiles}</p>
            )}
          </div>
          <div>
            <p className="text-[11px] text-gray-500 font-medium">Target Protein</p>
            <p className="text-sm font-semibold text-emerald-800 mt-0.5">{data.compoundOverview.target}</p>
            {data.compoundOverview.formula && (
              <p className="text-xs text-gray-500 font-mono mt-1">Formula: {data.compoundOverview.formula}</p>
            )}
          </div>
        </div>
      </div>

      {/* 2. Molecular Profile */}
      <div className="space-y-3">
        <h3 className="text-xs font-semibold text-gray-400 uppercase tracking-widest">
          Molecular Profile
        </h3>
        <div className="grid grid-cols-2 sm:grid-cols-4 gap-3">
          <div className="bg-white border border-gray-200/70 rounded-lg p-3">
            <p className="text-[10px] text-gray-400 uppercase font-semibold">Molecular Weight</p>
            <p className="text-base font-bold text-gray-900 mt-1 font-mono">{data.molecularProfile.mw} <span className="text-xs font-normal text-gray-400">g/mol</span></p>
          </div>
          <div className="bg-white border border-gray-200/70 rounded-lg p-3">
            <p className="text-[10px] text-gray-400 uppercase font-semibold">LogP (Lipophilicity)</p>
            <p className="text-base font-bold text-gray-900 mt-1 font-mono">{data.molecularProfile.logp}</p>
          </div>
          <div className="bg-white border border-gray-200/70 rounded-lg p-3">
            <p className="text-[10px] text-gray-400 uppercase font-semibold">H-Bond Donors</p>
            <p className="text-base font-bold text-gray-900 mt-1 font-mono">{data.molecularProfile.hbd}</p>
          </div>
          <div className="bg-white border border-gray-200/70 rounded-lg p-3">
            <p className="text-[10px] text-gray-400 uppercase font-semibold">H-Bond Acceptors</p>
            <p className="text-base font-bold text-gray-900 mt-1 font-mono">{data.molecularProfile.hba}</p>
          </div>
        </div>
      </div>

      {/* 3. Interaction Analysis */}
      <div className="space-y-3">
        <h3 className="text-xs font-semibold text-gray-400 uppercase tracking-widest">
          Interaction Analysis
        </h3>
        <div className="bg-emerald-50/50 border border-emerald-100 rounded-lg p-4 space-y-2">
          <p className="text-[11px] font-semibold text-emerald-800 uppercase tracking-wider">AI Summary</p>
          <p className="text-sm text-gray-800 leading-relaxed italic">
            "{data.interactionAnalysis.aiSummary}"
          </p>
          {data.interactionAnalysis.affinityScore && (
            <div className="pt-2 flex items-center gap-2 text-xs font-medium text-emerald-800">
              <span>Predicted Affinity:</span>
              <span className="font-mono font-bold">{data.interactionAnalysis.affinityScore}</span>
              {data.interactionAnalysis.classification && (
                <span className="px-2 py-0.2 rounded bg-emerald-100/70 text-emerald-800 text-[10px]">
                  {data.interactionAnalysis.classification}
                </span>
              )}
            </div>
          )}
        </div>
      </div>

      {/* 4. ADMET Insights */}
      <div className="space-y-3">
        <h3 className="text-xs font-semibold text-gray-400 uppercase tracking-widest">
          ADMET Insights
        </h3>
        <div className="space-y-2">
          {data.admetInsights.map((insight, idx) => (
            <div
              key={idx}
              className="flex items-start gap-2.5 p-3 rounded-lg bg-gray-50/80 border border-gray-100 text-xs"
            >
              {insight.status === 'good' ? (
                <CheckCircle2 className="w-4 h-4 text-emerald-600 shrink-0 mt-0.5" />
              ) : insight.status === 'warning' ? (
                <AlertTriangle className="w-4 h-4 text-amber-500 shrink-0 mt-0.5" />
              ) : (
                <XCircle className="w-4 h-4 text-red-500 shrink-0 mt-0.5" />
              )}
              <div>
                <p className="font-semibold text-gray-900">{insight.label}</p>
                <p className="text-gray-500 mt-0.5 leading-relaxed">{insight.text}</p>
              </div>
            </div>
          ))}
        </div>
      </div>

      {/* 5. AI Recommendation */}
      <div className="space-y-3">
        <h3 className="text-xs font-semibold text-gray-400 uppercase tracking-widest">
          AI Recommendation
        </h3>
        <div className="bg-white border-l-4 border-emerald-600 border-y border-r border-gray-200/70 rounded-r-lg p-4">
          <p className="text-sm text-gray-800 leading-relaxed">
            "{data.recommendation}"
          </p>
        </div>
      </div>

      {/* Footer controls */}
      <div className="pt-2 flex items-center justify-between border-t border-gray-100 text-xs text-gray-400">
        <span>DTIV Automated In Silico Intelligence System</span>
        <button
          onClick={handleGenerate}
          className="text-emerald-700 hover:text-emerald-900 font-medium inline-flex items-center gap-1"
        >
          <RefreshCw className="w-3 h-3" /> Re-generate Report
        </button>
      </div>
    </section>
  );
};

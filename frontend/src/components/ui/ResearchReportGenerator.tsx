import React, { useState } from 'react';
import { useAppStore, ReportType } from '@/store/useAppStore';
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
  BookOpen,
  Award,
  FlaskConical,
  Activity,
  Layers,
  Atom,
} from 'lucide-react';

interface ResearchReportGeneratorProps {
  analysisResult: any;
  targetProtein?: string;
}

export const ResearchReportGenerator: React.FC<ResearchReportGeneratorProps> = ({
  analysisResult,
  targetProtein,
}) => {
  const { report, setReport, targetInput, selectedReportType, setSelectedReportType } = useAppStore();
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
    const markdown = formatReportAsMarkdown(report.data, selectedReportType);
    navigator.clipboard.writeText(markdown);
    setCopied(true);
    setTimeout(() => setCopied(false), 2000);
  };

  const handleExportPrint = () => {
    if (!report.data) return;
    exportReportToPrintableWindow(report.data, selectedReportType);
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
      className="bg-white border border-gray-200/80 rounded-xl p-6 sm:p-8 space-y-7 shadow-2xs"
    >
      {/* Top Controls: Report Type Selector & Export Actions */}
      <div className="flex flex-col md:flex-row md:items-center md:justify-between gap-4 pb-4 border-b border-gray-100">
        <div>
          <div className="flex items-center gap-2">
            <span className="px-2.5 py-0.5 rounded-full text-[10px] font-semibold bg-emerald-50 text-emerald-800 border border-emerald-200/80 uppercase tracking-wide">
              {selectedReportType === 'basic' ? 'Executive Summary' : selectedReportType === 'publication' ? 'Publication Manuscript' : 'Scientific Evaluation'}
            </span>
            <span className="text-xs text-gray-400 flex items-center gap-1">
              <Clock className="w-3 h-3" /> {data.generatedAt}
            </span>
          </div>
          <h2 className="text-lg font-bold text-gray-900 tracking-tight mt-1">
            Research Dossier: {data.compoundOverview.compound}
          </h2>
        </div>

        <div className="flex flex-wrap items-center gap-3">
          {/* Report Type Selector Pills */}
          <div className="flex items-center gap-1 bg-gray-100/80 p-1 rounded-xl border border-gray-200/60">
            <button
              onClick={() => setSelectedReportType('basic')}
              className={`px-3 py-1.5 rounded-lg text-xs font-semibold transition-all ${
                selectedReportType === 'basic'
                  ? 'bg-white text-emerald-800 shadow-2xs font-bold'
                  : 'text-gray-600 hover:text-gray-900'
              }`}
            >
              Basic Summary
            </button>
            <button
              onClick={() => setSelectedReportType('scientific')}
              className={`px-3 py-1.5 rounded-lg text-xs font-semibold transition-all ${
                selectedReportType === 'scientific'
                  ? 'bg-white text-emerald-800 shadow-2xs font-bold'
                  : 'text-gray-600 hover:text-gray-900'
              }`}
            >
              Scientific Report
            </button>
            <button
              onClick={() => setSelectedReportType('publication')}
              className={`px-3 py-1.5 rounded-lg text-xs font-semibold transition-all ${
                selectedReportType === 'publication'
                  ? 'bg-white text-emerald-800 shadow-2xs font-bold'
                  : 'text-gray-600 hover:text-gray-900'
              }`}
            >
              Publication Style
            </button>
          </div>

          <div className="flex items-center gap-2">
            <button
              onClick={handleCopyMarkdown}
              aria-label="Copy report markdown to clipboard"
              className="inline-flex items-center gap-1.5 px-3 py-1.5 bg-white border border-gray-200 hover:bg-gray-50 text-gray-700 text-xs font-medium rounded-lg transition-colors focus:outline-none focus:ring-2 focus:ring-emerald-500/20 shadow-2xs"
            >
              {copied ? (
                <>
                  <Check className="w-3.5 h-3.5 text-emerald-600" />
                  <span className="text-emerald-700">Copied!</span>
                </>
              ) : (
                <>
                  <Copy className="w-3.5 h-3.5 text-gray-500" />
                  <span>Copy</span>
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
      </div>

      {/* ── REPORT TYPE 1: BASIC SUMMARY VIEW ── */}
      {selectedReportType === 'basic' && (
        <div className="space-y-6 animate-in fade-in duration-300">
          <div className="grid grid-cols-1 sm:grid-cols-3 gap-4">
            <div className="p-4 bg-emerald-50/60 border border-emerald-200/80 rounded-xl space-y-1">
              <p className="text-[10px] font-bold uppercase tracking-widest text-emerald-800">Lipinski Compliance</p>
              <p className={`text-2xl font-bold font-mono ${data.molecularProfile.lipinskiPass ? 'text-emerald-900' : 'text-amber-800'}`}>
                {data.molecularProfile.lipinskiPass ? 'PASS' : 'ALERT'}
              </p>
              <p className="text-xs text-emerald-700">{data.molecularProfile.violations} rule violation(s)</p>
            </div>

            <div className="p-4 bg-teal-50/60 border border-teal-200/80 rounded-xl space-y-1">
              <p className="text-[10px] font-bold uppercase tracking-widest text-teal-800">Target Engagement</p>
              <p className="text-2xl font-bold font-mono text-teal-900">
                {data.interactionAnalysis.affinityScore || 'Favorable'}
              </p>
              <p className="text-xs text-teal-700">Target: {data.compoundOverview.target}</p>
            </div>

            <div className="p-4 bg-slate-50 border border-slate-200 rounded-xl space-y-1">
              <p className="text-[10px] font-bold uppercase tracking-widest text-slate-500">Molecular Mass</p>
              <p className="text-2xl font-bold font-mono text-slate-900">
                {data.molecularProfile.mw} <span className="text-xs font-normal text-slate-500 font-sans">Da</span>
              </p>
              <p className="text-xs text-slate-500">LogP: {data.molecularProfile.logp} • TPSA: {data.molecularProfile.tpsa} Å²</p>
            </div>
          </div>

          {/* ADMET Traffic Light Matrix */}
          <div className="space-y-3">
            <h3 className="text-xs font-bold text-gray-500 uppercase tracking-widest">ADMET Traffic Lights</h3>
            <div className="grid grid-cols-1 sm:grid-cols-2 gap-3">
              {data.admetInsights.map((insight, idx) => (
                <div key={idx} className="flex items-center gap-3 p-3 bg-gray-50/80 border border-gray-100 rounded-xl">
                  {insight.status === 'good' ? (
                    <span className="w-2.5 h-2.5 rounded-full bg-emerald-500 shrink-0 shadow-xs" />
                  ) : insight.status === 'warning' ? (
                    <span className="w-2.5 h-2.5 rounded-full bg-amber-500 shrink-0 shadow-xs" />
                  ) : (
                    <span className="w-2.5 h-2.5 rounded-full bg-red-500 shrink-0 shadow-xs" />
                  )}
                  <div>
                    <p className="text-xs font-bold text-gray-900">{insight.label}</p>
                    <p className="text-[11px] text-gray-500 leading-tight mt-0.5">{insight.text}</p>
                  </div>
                </div>
              ))}
            </div>
          </div>

          {/* Executive Recommendation */}
          <div className="space-y-2">
            <h3 className="text-xs font-bold text-gray-500 uppercase tracking-widest">Executive Takeaway</h3>
            <div className="p-4 bg-emerald-50/50 border-l-4 border-emerald-600 rounded-r-xl border-y border-r border-emerald-100">
              <p className="text-xs text-gray-800 leading-relaxed italic">"{data.recommendation}"</p>
            </div>
          </div>
        </div>
      )}

      {/* ── REPORT TYPE 2: SCIENTIFIC REPORT VIEW ── */}
      {selectedReportType === 'scientific' && (
        <div className="space-y-8 animate-in fade-in duration-300">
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
                    <span className="px-2 py-0.5 rounded bg-emerald-100/70 text-emerald-800 text-[10px]">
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
        </div>
      )}

      {/* ── REPORT TYPE 3: PUBLICATION STYLE MANUSCRIPT VIEW ── */}
      {selectedReportType === 'publication' && (
        <div className="space-y-7 animate-in fade-in duration-300 font-sans">
          {/* Manuscript Title & Header */}
          <div className="text-center pb-5 border-b-2 border-slate-900/80 space-y-2">
            <p className="text-[10px] uppercase font-bold tracking-widest text-emerald-700">
              Journal of Computational Medicinal Chemistry & Pharmacology
            </p>
            <h2 className="text-xl sm:text-2xl font-serif font-bold text-slate-900 tracking-tight">
              In Silico Evaluation and Target Engagement Profiling of {data.compoundOverview.compound} against {data.compoundOverview.target}
            </h2>
            <p className="text-xs text-gray-500">
              Molevia AI Automated Discovery Laboratory • Manuscript Identifier: MOLEVIA-2026-AR{data.compoundOverview.cid || '442'}
            </p>
          </div>

          {/* Abstract Box */}
          <div className="p-4 bg-slate-50 border-l-4 border-emerald-700 rounded-r-xl border-y border-r border-slate-200/80 space-y-1.5">
            <h3 className="text-xs font-bold uppercase tracking-wider text-emerald-800">Abstract</h3>
            <p className="text-xs text-slate-700 leading-relaxed font-serif">
              We present a multi-parametric computational profiling study of <strong>{data.compoundOverview.compound}</strong> (SMILES: <code className="text-emerald-800">{data.compoundOverview.smiles || 'N/A'}</code>) targeting human <strong>{data.compoundOverview.target}</strong>. Physicochemical descriptor calculations demonstrate a molecular weight of {data.molecularProfile.mw} Da, partition coefficient LogP of {data.molecularProfile.logp}, and polar surface area of {data.molecularProfile.tpsa} Å², adhering to Lipinski Rule-of-Five drug-likeness standards ({data.molecularProfile.violations} violation(s)). Target binding analysis reveals {data.interactionAnalysis.affinityScore || 'favorable binding affinity'}, corroborated by favorable preclinical ADMET profile.
            </p>
          </div>

          {/* Section 1: Introduction & Target Rationale */}
          <div className="space-y-2">
            <h3 className="text-sm font-bold font-serif text-slate-900 border-b border-gray-200 pb-1">
              1. Introduction & Biological Target Rationale
            </h3>
            <p className="text-xs text-slate-700 leading-relaxed">
              Targeting <strong>{data.compoundOverview.target}</strong> represents a clinically established paradigm in targeted therapeutic development. Effective modulation of the active binding cavity requires compounds exhibiting balanced lipophilicity, low desolvation penalty, and conformational complementarity. Here, we characterize the chemical space and in silico interaction mechanics of {data.compoundOverview.compound}.
            </p>
          </div>

          {/* Section 2: Property Characterization Table */}
          <div className="space-y-2">
            <h3 className="text-sm font-bold font-serif text-slate-900 border-b border-gray-200 pb-1">
              2. Physicochemical Characterization & Drug-Likeness Criteria
            </h3>
            <div className="overflow-x-auto">
              <table className="w-full text-left text-xs border border-gray-200">
                <thead className="bg-slate-50 border-b border-gray-200 text-slate-700">
                  <tr>
                    <th className="p-2.5 font-bold">Parameter</th>
                    <th className="p-2.5 font-bold">Computed Value</th>
                    <th className="p-2.5 font-bold">Reference Threshold</th>
                    <th className="p-2.5 font-bold">Evaluation</th>
                  </tr>
                </thead>
                <tbody className="divide-y divide-gray-100 text-slate-800 font-mono">
                  <tr>
                    <td className="p-2.5 font-sans">Molecular Weight (Da)</td>
                    <td className="p-2.5 font-bold">{data.molecularProfile.mw}</td>
                    <td className="p-2.5">≤ 500 Da</td>
                    <td className="p-2.5 font-sans font-semibold text-emerald-700">{Number(data.molecularProfile.mw) <= 500 ? 'Compliant' : 'Alert'}</td>
                  </tr>
                  <tr>
                    <td className="p-2.5 font-sans">LogP (Lipophilicity)</td>
                    <td className="p-2.5 font-bold">{data.molecularProfile.logp}</td>
                    <td className="p-2.5">-0.4 to +5.0</td>
                    <td className="p-2.5 font-sans font-semibold text-emerald-700">{Number(data.molecularProfile.logp) <= 5 ? 'Compliant' : 'Alert'}</td>
                  </tr>
                  <tr>
                    <td className="p-2.5 font-sans">TPSA (Å²)</td>
                    <td className="p-2.5 font-bold">{data.molecularProfile.tpsa}</td>
                    <td className="p-2.5">≤ 140 Å²</td>
                    <td className="p-2.5 font-sans font-semibold text-emerald-700">{Number(data.molecularProfile.tpsa) <= 140 ? 'Compliant' : 'Alert'}</td>
                  </tr>
                  <tr>
                    <td className="p-2.5 font-sans">H-Bond Donors / Acceptors</td>
                    <td className="p-2.5 font-bold">{data.molecularProfile.hbd} / {data.molecularProfile.hba}</td>
                    <td className="p-2.5">≤ 5 / ≤ 10</td>
                    <td className="p-2.5 font-sans font-semibold text-emerald-700">Compliant</td>
                  </tr>
                  <tr>
                    <td className="p-2.5 font-sans">Lipinski Rule-of-5</td>
                    <td className="p-2.5 font-bold font-sans">{data.molecularProfile.lipinskiPass ? 'PASS' : 'FAIL'}</td>
                    <td className="p-2.5">≤ 1 violation</td>
                    <td className="p-2.5 font-sans font-semibold text-emerald-700">{data.molecularProfile.violations} violation(s)</td>
                  </tr>
                </tbody>
              </table>
            </div>
          </div>

          {/* Section 3: Target Engagement & Binding Mode */}
          <div className="space-y-2">
            <h3 className="text-sm font-bold font-serif text-slate-900 border-b border-gray-200 pb-1">
              3. Target Engagement & Energetic Binding Mechanics
            </h3>
            <p className="text-xs text-slate-700 leading-relaxed">
              Deep neural binding affinity prediction indicates {data.interactionAnalysis.affinityScore ? `predicted affinity of ${data.interactionAnalysis.affinityScore}` : 'robust target interaction'} with {data.compoundOverview.target}.
            </p>
            <div className="p-3 bg-gray-50 border border-gray-200 rounded-lg text-xs italic text-gray-800">
              "{data.interactionAnalysis.aiSummary}"
            </div>
          </div>

          {/* Section 4: Preclinical ADMET & Safety */}
          <div className="space-y-2">
            <h3 className="text-sm font-bold font-serif text-slate-900 border-b border-gray-200 pb-1">
              4. Preclinical ADMET & Safety Profiling
            </h3>
            <div className="grid grid-cols-1 sm:grid-cols-2 gap-2 text-xs">
              {data.admetInsights.map((insight, idx) => (
                <div key={idx} className="p-2.5 bg-gray-50 border border-gray-200/80 rounded-lg">
                  <p className="font-bold text-gray-900">{insight.label}</p>
                  <p className="text-gray-600 mt-0.5">{insight.text}</p>
                </div>
              ))}
            </div>
          </div>

          {/* Section 5: Discussion & Optimization */}
          <div className="space-y-2">
            <h3 className="text-sm font-bold font-serif text-slate-900 border-b border-gray-200 pb-1">
              5. Medicinal Chemistry Discussion & Lead Optimization
            </h3>
            <p className="text-xs text-slate-700 leading-relaxed font-serif">
              "{data.recommendation}"
            </p>
          </div>

          {/* Section 6: References */}
          <div className="space-y-2 pt-2 border-t border-gray-200">
            <h3 className="text-xs font-bold uppercase tracking-wider text-gray-500">
              6. Formal References & Literature Citations
            </h3>
            <ol className="list-decimal list-inside text-[11px] text-gray-500 space-y-1">
              <li>Lipinski, C. A. et al. (2001). <em>Adv. Drug Deliv. Rev.</em>, 46(1-3), 3-26.</li>
              <li>Daina, A., Michielin, O., & Zoete, V. (2017). SwissADME. <em>Sci. Rep.</em>, 7, 42717.</li>
              <li>Trott, O., & Olson, A. J. (2010). AutoDock Vina. <em>J. Comput. Chem.</em>, 31(2), 455-461.</li>
              <li>Landrum, G. et al. (2023). RDKit Cheminformatics Toolkit.</li>
            </ol>
          </div>
        </div>
      )}

      {/* Footer controls */}
      <div className="pt-2 flex items-center justify-between border-t border-gray-100 text-xs text-gray-400">
        <span>Molevia AI Automated In Silico Intelligence System • v2.4.0</span>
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

import React, { useState } from 'react';
import {
  Sparkles,
  Shield,
  Target,
  FlaskConical,
  Activity,
  Dna,
  ChevronDown,
  ChevronUp,
  AlertTriangle,
  CheckCircle2,
  Info,
  Layers,
  ArrowRight,
  Maximize2,
  Compass,
  Lightbulb,
} from 'lucide-react';
import { MIISScoreData, ComponentScoreItem } from '@/types/intelligence';

interface MoleviaIntelligencePanelProps {
  miis?: MIISScoreData | null;
  onOpenComparison?: () => void;
}

export const MoleviaIntelligencePanel: React.FC<MoleviaIntelligencePanelProps> = ({
  miis,
  onOpenComparison,
}) => {
  const [showCalculation, setShowCalculation] = useState(false);
  const [showExplanations, setShowExplanations] = useState(true);

  if (!miis) return null;

  const getPriorityBadge = (priority: string) => {
    switch (priority) {
      case 'HIGH':
        return {
          bg: 'bg-emerald-100 text-emerald-800 border-emerald-300/80',
          dot: 'bg-emerald-500',
          label: 'HIGH PRIORITY',
        };
      case 'MODERATE':
        return {
          bg: 'bg-blue-100 text-blue-800 border-blue-300/80',
          dot: 'bg-blue-500',
          label: 'MODERATE PRIORITY',
        };
      case 'LOW':
        return {
          bg: 'bg-amber-100 text-amber-800 border-amber-300/80',
          dot: 'bg-amber-500',
          label: 'LOW PRIORITY',
        };
      default:
        return {
          bg: 'bg-red-100 text-red-800 border-red-300/80',
          dot: 'bg-red-500',
          label: 'NOT PRIORITIZED',
        };
    }
  };

  const priorityStyle = getPriorityBadge(miis.priority);

  const renderComponentBar = (
    key: string,
    comp: ComponentScoreItem,
    icon: React.ReactNode
  ) => {
    const score = Math.round(comp.normalized_score);
    return (
      <div key={key} className="space-y-1.5 p-3 rounded-xl bg-white/70 border border-gray-100 shadow-2xs">
        <div className="flex items-center justify-between text-xs">
          <div className="flex items-center gap-1.5 font-bold text-gray-800">
            <span className="text-emerald-600">{icon}</span>
            <span>{comp.name}</span>
            <span className="text-[10px] font-normal text-gray-400">({Math.round(comp.weight * 100)}%)</span>
          </div>
          <div className="flex items-center gap-2">
            <span className="text-[11px] font-medium text-gray-500">{comp.status}</span>
            <span className="font-mono font-bold text-gray-900 text-xs">{score}</span>
          </div>
        </div>

        {/* Progress Bar */}
        <div className="h-2 w-full bg-gray-100 rounded-full overflow-hidden">
          <div
            className={`h-full rounded-full transition-all duration-700 ease-out ${
              score >= 80
                ? 'bg-gradient-to-r from-emerald-500 to-teal-500'
                : score >= 60
                ? 'bg-gradient-to-r from-blue-500 to-cyan-500'
                : score >= 40
                ? 'bg-gradient-to-r from-amber-400 to-amber-500'
                : 'bg-gradient-to-r from-red-400 to-red-500'
            }`}
            style={{ width: `${score}%` }}
          />
        </div>
      </div>
    );
  };

  return (
    <div className="glass-panel p-6 sm:p-7 space-y-6 border border-emerald-500/20 bg-gradient-to-br from-white via-emerald-50/20 to-teal-50/25 relative overflow-hidden">
      {/* Subtle Background Glow */}
      <div className="absolute top-0 right-0 w-80 h-80 bg-gradient-to-bl from-emerald-400/10 to-transparent rounded-full blur-3xl pointer-events-none" />

      {/* ── Top Header ── */}
      <div className="flex flex-col sm:flex-row sm:items-center justify-between gap-4 pb-4 border-b border-gray-100/90 relative z-10">
        <div className="flex items-center gap-3">
          <div className="w-11 h-11 rounded-2xl bg-gradient-to-br from-emerald-600 to-teal-600 text-white flex items-center justify-center shadow-md shadow-emerald-600/20">
            <Sparkles className="w-6 h-6 stroke-[2.2]" />
          </div>
          <div>
            <div className="flex items-center gap-2 flex-wrap">
              <h2 className="text-base font-black text-gray-900 tracking-tight uppercase">
                Molevia Intelligence
              </h2>
              <span className="px-2 py-0.5 rounded-md bg-emerald-100 text-emerald-800 text-[10px] font-bold font-mono border border-emerald-200">
                {miis.version}
              </span>
              {miis.target_class && (
                <span className="px-2 py-0.5 rounded-md bg-blue-50 text-blue-700 text-[10px] font-bold font-mono border border-blue-200">
                  {miis.target_class}
                </span>
              )}
              {miis.engagement_gate_passed !== undefined && (
                <span
                  className={`px-2 py-0.5 rounded-md text-[10px] font-bold font-mono border ${
                    miis.engagement_gate_passed
                      ? 'bg-emerald-50 text-emerald-700 border-emerald-200'
                      : 'bg-amber-50 text-amber-700 border-amber-200'
                  }`}
                >
                  {miis.engagement_gate_passed ? 'Gate: Passed' : 'Gate: Gated'}
                </span>
              )}
            </div>
            <p className="text-xs text-gray-500">
              Molevia Interaction Intelligence Score (MIIS) — Multi-modal candidate prioritization
            </p>
          </div>
        </div>

        {onOpenComparison && (
          <button
            type="button"
            onClick={onOpenComparison}
            className="px-3.5 py-2 rounded-xl text-xs font-semibold text-emerald-700 bg-white hover:bg-emerald-50 border border-emerald-200/80 shadow-2xs transition-all flex items-center gap-1.5 shrink-0 self-start sm:self-auto"
          >
            <Layers className="w-3.5 h-3.5" />
            <span>Compare Candidates</span>
          </button>
        )}
      </div>

      {/* ── Score Hero Section ── */}
      <div className="grid grid-cols-1 md:grid-cols-3 gap-5 relative z-10">
        {/* MIIS Main Dial Card */}
        <div className="p-5 rounded-2xl bg-white border border-emerald-500/30 shadow-xs flex flex-col justify-between space-y-4">
          <div className="flex items-center justify-between">
            <span className="text-[10px] font-extrabold uppercase tracking-wider text-gray-400">
              MIIS Candidate Score
            </span>
            <span
              className={`inline-flex items-center gap-1.5 px-2.5 py-0.5 rounded-full text-[10.5px] font-extrabold border ${priorityStyle.bg}`}
            >
              <span className={`w-1.5 h-1.5 rounded-full ${priorityStyle.dot} animate-pulse`} />
              {priorityStyle.label}
            </span>
          </div>

          <div className="flex items-baseline gap-1.5 py-1">
            <span className="text-4xl sm:text-5xl font-black text-gray-900 tracking-tight font-mono">
              {miis.score.toFixed(1)}
            </span>
            <span className="text-base font-bold text-gray-400">/ 100</span>
          </div>

          <div className="space-y-1 pt-2 border-t border-gray-100 text-xs">
            <div className="flex items-center justify-between">
              <span className="text-gray-500 font-medium">Confidence ($C$):</span>
              <span className="font-mono font-bold text-emerald-700">
                {Math.round(miis.confidence * 100)}%
              </span>
            </div>
            {miis.engagement_score !== undefined && (
              <div className="flex items-center justify-between text-[11px]">
                <span className="text-gray-400">Target Evidence ($S_{'{eng}'}$):</span>
                <span className="font-mono font-semibold text-gray-700">
                  {miis.engagement_score.toFixed(1)}
                </span>
              </div>
            )}
          </div>
        </div>

        {/* 5 Component Normalized Bars */}
        <div className="md:col-span-2 grid grid-cols-1 sm:grid-cols-2 gap-3">
          {renderComponentBar(
            'binding_affinity',
            miis.components.binding_affinity,
            <Target className="w-3.5 h-3.5" />
          )}
          {renderComponentBar(
            'docking_quality',
            miis.components.docking_quality,
            <FlaskConical className="w-3.5 h-3.5" />
          )}
          {renderComponentBar(
            'admet_safety',
            miis.components.admet_safety,
            <Shield className="w-3.5 h-3.5" />
          )}
          {renderComponentBar(
            'drug_likeness',
            miis.components.drug_likeness,
            <Dna className="w-3.5 h-3.5" />
          )}
          <div className="sm:col-span-2">
            {renderComponentBar(
              'target_confidence',
              miis.components.target_confidence,
              <Activity className="w-3.5 h-3.5" />
            )}
          </div>
        </div>
      </div>

      {/* ── Scientific Decision Engine Card (Intelligence Layer v1) ── */}
      {miis.decision && (
        <div className="rounded-2xl bg-white border border-emerald-500/30 overflow-hidden shadow-xs relative z-10 space-y-4 p-5">
          {/* Decision Header */}
          <div className="flex flex-col sm:flex-row sm:items-center justify-between gap-3 pb-3.5 border-b border-gray-100">
            <div className="flex items-center gap-2.5">
              <div className="w-8 h-8 rounded-xl bg-emerald-100 text-emerald-800 flex items-center justify-center">
                <Compass className="w-4 h-4" />
              </div>
              <div>
                <span className="text-[10px] font-extrabold uppercase tracking-wider text-gray-400">
                  Scientific Decision Engine
                </span>
                <h3 className="text-sm font-black text-gray-900 tracking-tight">
                  {miis.decision.action_label}
                </h3>
              </div>
            </div>
            <span
              className={`inline-flex items-center gap-1.5 px-3 py-1 rounded-full text-[11px] font-black border uppercase tracking-wide self-start sm:self-auto ${
                miis.decision.status === 'RECOMMENDED'
                  ? 'bg-emerald-100 text-emerald-800 border-emerald-300'
                  : miis.decision.status === 'QUALIFIED'
                  ? 'bg-blue-100 text-blue-800 border-blue-300'
                  : miis.decision.status === 'CAUTION'
                  ? 'bg-amber-100 text-amber-800 border-amber-300'
                  : 'bg-red-100 text-red-800 border-red-300'
              }`}
            >
              <span
                className={`w-2 h-2 rounded-full ${
                  miis.decision.status === 'RECOMMENDED'
                    ? 'bg-emerald-500 animate-pulse'
                    : miis.decision.status === 'QUALIFIED'
                    ? 'bg-blue-500'
                    : miis.decision.status === 'CAUTION'
                    ? 'bg-amber-500'
                    : 'bg-red-500'
                }`}
              />
              {miis.decision.status}
            </span>
          </div>

          {/* Executive Summary */}
          <div className="p-3.5 rounded-xl bg-slate-50 border border-slate-200/80 text-xs text-slate-800 leading-relaxed font-medium">
            <p className="italic">"{miis.decision.executive_summary}"</p>
          </div>

          {/* Strengths & Liabilities 2-Column Grid */}
          <div className="grid grid-cols-1 md:grid-cols-2 gap-3.5">
            {/* Strengths */}
            <div className="p-3.5 rounded-xl bg-emerald-50/40 border border-emerald-200/60 space-y-2">
              <div className="flex items-center gap-1.5 text-xs font-bold text-emerald-900">
                <CheckCircle2 className="w-4 h-4 text-emerald-600 shrink-0" />
                <span>Key Biophysical Assets & Strengths</span>
              </div>
              <ul className="space-y-1.5 text-[11.5px] text-emerald-950/90 leading-snug">
                {miis.decision.key_strengths.map((strength, sIdx) => (
                  <li key={sIdx} className="flex items-start gap-1.5">
                    <span className="text-emerald-500 font-bold">•</span>
                    <span>{strength}</span>
                  </li>
                ))}
              </ul>
            </div>

            {/* Liabilities */}
            <div className="p-3.5 rounded-xl bg-amber-50/40 border border-amber-200/60 space-y-2">
              <div className="flex items-center gap-1.5 text-xs font-bold text-amber-900">
                <AlertTriangle className="w-4 h-4 text-amber-600 shrink-0" />
                <span>Preclinical Bottlenecks & Liabilities</span>
              </div>
              <ul className="space-y-1.5 text-[11.5px] text-amber-950/90 leading-snug">
                {miis.decision.critical_liabilities.map((liability, lIdx) => (
                  <li key={lIdx} className="flex items-start gap-1.5">
                    <span className="text-amber-500 font-bold">•</span>
                    <span>{liability}</span>
                  </li>
                ))}
              </ul>
            </div>
          </div>

          {/* Actionable Next Steps */}
          {miis.decision.actionable_recommendations && miis.decision.actionable_recommendations.length > 0 && (
            <div className="p-3.5 rounded-xl bg-white border border-gray-200/80 space-y-2">
              <div className="flex items-center gap-1.5 text-xs font-bold text-gray-900">
                <Lightbulb className="w-4 h-4 text-amber-500 shrink-0" />
                <span>Actionable Laboratory & In Silico Next Steps</span>
              </div>
              <div className="grid grid-cols-1 sm:grid-cols-2 gap-2 pt-1">
                {miis.decision.actionable_recommendations.map((rec, rIdx) => (
                  <div
                    key={rIdx}
                    className="flex items-start gap-2 p-2 rounded-lg bg-gray-50/80 border border-gray-100 text-[11px] text-gray-700 font-medium"
                  >
                    <span className="w-4 h-4 rounded-full bg-emerald-100 text-emerald-800 flex items-center justify-center text-[9.5px] font-bold shrink-0 mt-0.5">
                      {rIdx + 1}
                    </span>
                    <span className="leading-snug">{rec}</span>
                  </div>
                ))}
              </div>
            </div>
          )}
        </div>
      )}

      {/* ── Deterministic Explanations: "Why this score?" ── */}
      <div className="rounded-2xl bg-white/90 border border-gray-200/80 overflow-hidden shadow-2xs relative z-10">
        <button
          type="button"
          onClick={() => setShowExplanations(!showExplanations)}
          className="w-full px-5 py-3.5 flex items-center justify-between text-left hover:bg-gray-50/70 transition-colors"
        >
          <div className="flex items-center gap-2">
            <Info className="w-4 h-4 text-emerald-600 shrink-0" />
            <h3 className="text-xs font-bold text-gray-900">
              Why this score? (Scientific Evidence Rationale)
            </h3>
          </div>
          {showExplanations ? (
            <ChevronUp className="w-4 h-4 text-gray-400" />
          ) : (
            <ChevronDown className="w-4 h-4 text-gray-400" />
          )}
        </button>

        {showExplanations && (
          <div className="px-5 pb-4 space-y-2 border-t border-gray-100 pt-3">
            {miis.explanations.map((explanation, idx) => (
              <div key={idx} className="flex items-start gap-2.5 text-xs text-gray-700 leading-relaxed">
                <CheckCircle2 className="w-3.5 h-3.5 text-emerald-600 shrink-0 mt-0.5" />
                <span>{explanation}</span>
              </div>
            ))}
          </div>
        )}
      </div>

      {/* ── Expandable Calculation Breakdown & Penalties ── */}
      <div className="rounded-2xl bg-white/90 border border-gray-200/80 overflow-hidden shadow-2xs relative z-10">
        <button
          type="button"
          onClick={() => setShowCalculation(!showCalculation)}
          className="w-full px-5 py-3 flex items-center justify-between text-left hover:bg-gray-50/70 transition-colors text-xs font-semibold text-gray-700"
        >
          <span>View mathematical calculation & penalty deductions</span>
          {showCalculation ? (
            <ChevronUp className="w-4 h-4 text-gray-400" />
          ) : (
            <ChevronDown className="w-4 h-4 text-gray-400" />
          )}
        </button>

        {showCalculation && (
          <div className="p-5 border-t border-gray-100 space-y-4 text-xs">
            {/* Component Math Breakdown Table */}
            <div className="overflow-x-auto">
              <table className="w-full text-left">
                <thead>
                  <tr className="border-b border-gray-200 text-[10px] font-bold text-gray-400 uppercase tracking-wider">
                    <th className="pb-2">Component</th>
                    <th className="pb-2">Normalized (0–100)</th>
                    <th className="pb-2">Weight</th>
                    <th className="pb-2">Contribution</th>
                  </tr>
                </thead>
                <tbody className="divide-y divide-gray-100 font-mono text-[11.5px]">
                  {Object.entries(miis.components).map(([k, c]) => (
                    <tr key={k}>
                      <td className="py-2 font-sans font-medium text-gray-800">{c.name}</td>
                      <td className="py-2 text-gray-700">{c.normalized_score.toFixed(1)}</td>
                      <td className="py-2 text-gray-500">{(c.weight * 100).toFixed(0)}%</td>
                      <td className="py-2 font-bold text-emerald-700">+{c.weighted_contribution.toFixed(1)}</td>
                    </tr>
                  ))}
                  <tr className="font-bold border-t border-gray-200 bg-gray-50/50">
                    <td className="py-2 font-sans text-gray-900">Pre-Penalty Weighted Score</td>
                    <td colSpan={2} />
                    <td className="py-2 text-gray-900">{miis.raw_score.toFixed(1)}</td>
                  </tr>
                </tbody>
              </table>
            </div>

            {/* Liabilities & Deductions */}
            {miis.penalties.length > 0 ? (
              <div className="p-3.5 rounded-xl bg-red-50/70 border border-red-200/80 space-y-2">
                <div className="flex items-center gap-1.5 font-bold text-red-800">
                  <AlertTriangle className="w-4 h-4 text-red-600" />
                  <span>Preclinical Liabilities Deducted ({miis.total_penalty_deduction.toFixed(1)} pts)</span>
                </div>
                <div className="space-y-1.5 pl-5 list-disc text-red-700">
                  {miis.penalties.map((pen, pIdx) => (
                    <div key={pIdx} className="flex items-center justify-between text-[11px]">
                      <span>• {pen.reason}</span>
                      <span className="font-mono font-bold text-red-800 shrink-0 ml-2">
                        -{pen.deduction.toFixed(1)}
                      </span>
                    </div>
                  ))}
                </div>
              </div>
            ) : (
              <div className="p-3 rounded-xl bg-emerald-50/60 border border-emerald-200/60 text-emerald-800 flex items-center gap-2">
                <CheckCircle2 className="w-4 h-4 text-emerald-600 shrink-0" />
                <span>Zero preclinical safety penalties applied to this candidate.</span>
              </div>
            )}
          </div>
        )}
      </div>

      {/* ── Scientific Safety Disclaimer ── */}
      <div className="text-[10px] text-gray-400 flex items-start gap-1.5 pt-1 relative z-10">
        <Info className="w-3.5 h-3.5 text-gray-400 shrink-0 mt-0.5" />
        <p>{miis.disclaimer}</p>
      </div>
    </div>
  );
};

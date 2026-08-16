import React, { useEffect, useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { LeadOptResponse, BioisostereResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { Sparkles, ArrowRight, RefreshCw, Sliders, Target, CheckCircle2, Copy } from 'lucide-react';

const COMMON_TARGETS = ['EGFR', 'TP53', 'HER2', 'COX2', 'BRAF', 'ACE2'];

export const LeadOptimizationPage: React.FC = () => {
  const { smilesInput, targetInput, setSmilesInput } = useAppStore();
  const [selectedTarget, setSelectedTarget] = useState(targetInput || 'EGFR');
  const [customSmiles, setCustomSmiles] = useState(smilesInput || '');
  const [optData, setOptData] = useState<LeadOptResponse | null>(null);
  const [bioData, setBioData] = useState<BioisostereResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  const fetchData = async (query?: string, targetSym?: string) => {
    const input = query !== undefined ? query : (customSmiles || smilesInput);
    const tgt = targetSym !== undefined ? targetSym : selectedTarget;
    if (!input.trim()) return;
    setLoading(true);
    setError(null);
    try {
      const [optRes, bioRes]: [any, any] = await Promise.all([
        apiClient.post('/optimize-lead', { smiles: input.trim(), target_symbol: tgt || 'EGFR', top_n: 5 }),
        apiClient.post('/suggest-bioisosteres', { smiles: input.trim() }),
      ]);
      setOptData(optRes);
      setBioData(bioRes);
      if (optRes?.smiles) {
        setSmilesInput(optRes.smiles);
      }
    } catch (err: any) {
      setError(err?.response?.data?.error || err?.message || 'Failed to analyze lead optimization');
    } finally {
      setLoading(false);
    }
  };

  useEffect(() => {
    if (smilesInput) {
      setCustomSmiles(smilesInput);
      fetchData(smilesInput, selectedTarget);
    }
  }, [smilesInput]);

  const handleTargetClick = (t: string) => {
    setSelectedTarget(t);
    fetchData(customSmiles, t);
  };

  const handleSubmit = (e: React.FormEvent) => {
    e.preventDefault();
    if (customSmiles.trim()) {
      fetchData(customSmiles.trim(), selectedTarget);
    }
  };

  return (
    <div className="space-y-6 pb-12">
      {/* 1. Header & Input Search Bar */}
      <div className="glass-panel p-5 space-y-4">
        <div className="flex flex-col sm:flex-row sm:items-center sm:justify-between gap-4">
          <div>
            <div className="flex items-center gap-2">
              <Sliders className="w-4 h-4 text-emerald-600" />
              <h2 className="text-base font-bold text-gray-900">Lead Optimization & Bioisostere Evolution</h2>
            </div>
            <p className="text-xs text-gray-500 mt-0.5">
              Matched Molecular Pair (MMP) analysis, Pareto multi-objective optimization, and bioisostere replacement.
            </p>
          </div>

          {/* Target chips */}
          <div className="flex flex-wrap items-center gap-1.5">
            <span className="text-xs text-gray-400 font-medium mr-1">Target:</span>
            {COMMON_TARGETS.map((t) => (
              <button
                key={t}
                onClick={() => handleTargetClick(t)}
                className={`px-2.5 py-1 rounded-xl text-xs font-mono font-medium transition-all ${
                  selectedTarget.toUpperCase() === t.toUpperCase()
                    ? 'bg-emerald-600 text-white shadow-sm font-bold'
                    : 'bg-white/80 border border-gray-200/80 text-gray-600 hover:border-emerald-300 hover:text-emerald-800'
                }`}
              >
                {t}
              </button>
            ))}
          </div>
        </div>

        <form onSubmit={handleSubmit} className="flex gap-2 pt-2 border-t border-gray-100">
          <input
            type="text"
            value={customSmiles}
            onChange={(e) => setCustomSmiles(e.target.value)}
            placeholder="Enter compound name or SMILES..."
            className="flex-1 bg-white/80 border border-gray-200/90 rounded-xl px-3.5 py-2 text-xs text-gray-900 placeholder-gray-400 focus:outline-none focus:bg-white focus:border-emerald-500 font-sans shadow-2xs"
          />
          <button
            type="submit"
            disabled={loading || !customSmiles.trim()}
            className="px-5 py-2 bg-gradient-to-r from-emerald-600 to-teal-600 hover:from-emerald-700 hover:to-teal-700 disabled:opacity-50 text-white text-xs font-semibold rounded-xl shadow-sm transition-all"
          >
            {loading ? 'Optimizing…' : 'Optimize Lead'}
          </button>
        </form>
      </div>

      {loading && (
        <div className="glass-panel flex flex-col items-center justify-center h-64 space-y-3">
          <Sparkles className="w-5 h-5 animate-spin text-emerald-600" />
          <p className="text-sm font-semibold text-gray-800">Running Pareto Multi-Objective Optimization…</p>
          <p className="text-xs text-gray-400">Evaluating bioisosteric substitutions, synthetic accessibility, and potency gains</p>
        </div>
      )}

      {error && !loading && (
        <div className="glass-panel p-6 space-y-3">
          <p className="text-sm font-medium text-red-700">{error}</p>
          <button
            onClick={() => fetchData(customSmiles, selectedTarget)}
            className="inline-flex items-center gap-1.5 px-3 py-1.5 bg-gray-100 hover:bg-gray-200 text-gray-700 text-xs font-medium rounded-lg transition-colors"
          >
            <RefreshCw className="w-3.5 h-3.5" /> Retry
          </button>
        </div>
      )}

      {!loading && !error && optData && (
        <div className="space-y-6 animate-in fade-in duration-300">
          {/* Candidates Table in glass-panel */}
          <div className="glass-panel overflow-hidden">
            <div className="px-5 pt-5 pb-3 border-b border-gray-100/80 flex items-center justify-between">
              <div>
                <h3 className="text-sm font-bold text-gray-900">Pareto Optimization Candidates</h3>
                <p className="text-xs text-gray-400 mt-0.5">Matched Molecular Pair (MMP) structural transformations</p>
              </div>
              {optData.baseline && (
                <span className="px-2.5 py-1 bg-emerald-50 text-emerald-800 border border-emerald-200 rounded-md text-xs font-mono font-bold">
                  Baseline: {optData.baseline.total_score} ({optData.baseline.classification})
                </span>
              )}
            </div>
            <div className="overflow-x-auto">
              <table className="w-full text-left">
                <thead>
                  <tr className="border-b border-gray-100 text-[10px] uppercase tracking-widest text-gray-400 bg-gray-50/50">
                    <th className="px-5 py-3 font-bold">Rank</th>
                    <th className="px-5 py-3 font-bold">Modified SMILES</th>
                    <th className="px-5 py-3 font-bold">Transformation</th>
                    <th className="px-5 py-3 font-bold">Score</th>
                    <th className="px-5 py-3 font-bold">Δ Score</th>
                    <th className="px-5 py-3 font-bold">Pareto Optimal</th>
                  </tr>
                </thead>
                <tbody className="divide-y divide-gray-50">
                  {optData.candidates.map((c) => (
                    <tr key={c.rank} className="hover:bg-white/80 transition-colors text-xs">
                      <td className="px-5 py-3.5 font-bold text-emerald-700 font-mono">#{c.rank}</td>
                      <td className="px-5 py-3.5 font-mono text-gray-700 max-w-[220px] truncate">{c.smiles}</td>
                      <td className="px-5 py-3.5 text-gray-900 font-medium">{c.transformation}</td>
                      <td className="px-5 py-3.5 font-bold text-gray-900 font-mono text-sm">{c.total_score}</td>
                      <td className="px-5 py-3.5 font-bold text-emerald-700 font-mono text-sm">+{c.delta_score}</td>
                      <td className="px-5 py-3.5">
                        <span className={`inline-block px-2.5 py-0.5 rounded-full text-[11px] font-bold ${
                          c.pareto_optimal
                            ? 'bg-emerald-50 text-emerald-800 border border-emerald-200'
                            : 'bg-gray-100 text-gray-500 border border-gray-200'
                        }`}>
                          {c.pareto_optimal ? 'Yes (Frontier)' : 'No'}
                        </span>
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </div>

          {/* Bioisostere Suggestions Grid */}
          {bioData && bioData.suggestions && bioData.suggestions.length > 0 && (
            <div className="space-y-3">
              <h3 className="text-sm font-bold text-gray-900">Bioisosteric Replacements</h3>
              <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
                {bioData.suggestions.map((s, idx) => (
                  <div key={idx} className="glass-panel p-5 space-y-3 hover:border-emerald-300 transition-all">
                    <div className="flex items-center justify-between pb-2 border-b border-gray-100/80">
                      <div className="flex items-center gap-2 text-xs font-bold text-gray-900">
                        <span className="font-mono text-gray-500 bg-gray-100 px-2 py-0.5 rounded-md">{s.original_group.split(' ')[0]}</span>
                        <ArrowRight className="w-3.5 h-3.5 text-emerald-600 shrink-0" />
                        <span className="text-emerald-700 font-mono bg-emerald-50 px-2 py-0.5 rounded-md">{s.replacement}</span>
                      </div>
                      <span className="px-2 py-0.5 bg-blue-50 text-blue-800 border border-blue-200 rounded-md text-[10px] font-bold uppercase">
                        {s.category}
                      </span>
                    </div>
                    <p className="text-xs text-gray-600 leading-relaxed">{s.rationale}</p>
                  </div>
                ))}
              </div>
            </div>
          )}
        </div>
      )}
    </div>
  );
};

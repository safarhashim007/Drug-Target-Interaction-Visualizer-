import React, { useEffect, useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { LeadOptResponse, BioisostereResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { Sparkles, ArrowRight, RefreshCw } from 'lucide-react';

export const LeadOptimizationPage: React.FC = () => {
  const { smilesInput, targetInput } = useAppStore();
  const [optData, setOptData] = useState<LeadOptResponse | null>(null);
  const [bioData, setBioData] = useState<BioisostereResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  const fetchData = async () => {
    if (!smilesInput) return;
    setLoading(true);
    setError(null);
    try {
      const [optRes, bioRes]: [any, any] = await Promise.all([
        apiClient.post('/optimize-lead', { smiles: smilesInput, target_symbol: targetInput || 'EGFR', top_n: 5 }),
        apiClient.post('/suggest-bioisosteres', { smiles: smilesInput }),
      ]);
      setOptData(optRes);
      setBioData(bioRes);
    } catch (err: any) {
      setError(err?.response?.data?.error || err?.message || 'Failed to analyze lead optimization');
    } finally {
      setLoading(false);
    }
  };

  useEffect(() => {
    fetchData();
  }, [smilesInput, targetInput]);

  if (loading) {
    return (
      <div className="flex flex-col items-center justify-center h-72 space-y-3">
        <Sparkles className="w-5 h-5 animate-spin text-emerald-600" />
        <p className="text-sm font-medium text-gray-700">Running Pareto Optimization…</p>
        <p className="text-xs text-gray-400">Evaluating bioisosteric substitutions and multi-objective Pareto front</p>
      </div>
    );
  }

  if (error || !optData) {
    return (
      <div className="bg-white rounded-xl border border-gray-200/70 p-6 space-y-3">
        <p className="text-sm font-medium text-gray-700">
          {!smilesInput
            ? 'No compound selected. Return to Workspace and run an analysis first.'
            : error || 'No optimization candidates available.'}
        </p>
        {smilesInput && error && (
          <button
            onClick={fetchData}
            className="inline-flex items-center gap-1.5 px-3 py-1.5 bg-gray-100 hover:bg-gray-200 text-gray-700 text-xs font-medium rounded-lg transition-colors"
          >
            <RefreshCw className="w-3.5 h-3.5" /> Retry
          </button>
        )}
      </div>
    );
  }

  return (
    <div className="space-y-8">
      {/* Header */}
      <div>
        <h2 className="text-lg font-semibold text-gray-900">Lead Optimization</h2>
        <div className="flex items-center gap-3 mt-1 text-xs text-gray-400 font-mono">
          <span>{smilesInput}</span>
          {targetInput && <><span>·</span><span>Target: {targetInput}</span></>}
          {optData.baseline && (
            <><span>·</span><span className="text-emerald-700 font-semibold">Baseline: {optData.baseline.total_score} ({optData.baseline.classification})</span></>
          )}
        </div>
      </div>

      {/* Optimization candidates table */}
      <div className="bg-white rounded-xl border border-gray-200/70 overflow-hidden">
        <div className="px-5 pt-5 pb-3">
          <h3 className="text-sm font-semibold text-gray-900">Optimization Candidates</h3>
          <p className="text-xs text-gray-400 mt-0.5">Matched Pair Transformations & Pareto Multi-Objective Optimization</p>
        </div>
        <div className="overflow-x-auto">
          <table className="w-full text-left">
            <thead>
              <tr className="border-t border-b border-gray-100 text-[10px] uppercase tracking-widest text-gray-400 bg-gray-50/60">
                <th className="px-5 py-3 font-semibold">Rank</th>
                <th className="px-5 py-3 font-semibold">SMILES</th>
                <th className="px-5 py-3 font-semibold">Transformation</th>
                <th className="px-5 py-3 font-semibold">Score</th>
                <th className="px-5 py-3 font-semibold">Δ Score</th>
                <th className="px-5 py-3 font-semibold">Pareto</th>
              </tr>
            </thead>
            <tbody className="divide-y divide-gray-50">
              {optData.candidates.map((c) => (
                <tr key={c.rank} className="hover:bg-gray-50/60 transition-colors text-sm">
                  <td className="px-5 py-3 font-semibold text-emerald-700 font-mono">#{c.rank}</td>
                  <td className="px-5 py-3 font-mono text-xs text-gray-600 max-w-[200px] truncate">{c.smiles}</td>
                  <td className="px-5 py-3 text-gray-700">{c.transformation}</td>
                  <td className="px-5 py-3 font-semibold text-gray-900 font-mono">{c.total_score}</td>
                  <td className="px-5 py-3 font-semibold text-emerald-700 font-mono">+{c.delta_score}</td>
                  <td className="px-5 py-3">
                    <span className={`px-2.5 py-0.5 rounded-full text-xs font-medium ${
                      c.pareto_optimal
                        ? 'bg-emerald-50 text-emerald-800 border border-emerald-200'
                        : 'bg-gray-100 text-gray-500 border border-gray-200'
                    }`}>
                      {c.pareto_optimal ? 'Yes' : 'No'}
                    </span>
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </div>

      {/* Bioisostere suggestions */}
      {bioData && bioData.suggestions && bioData.suggestions.length > 0 && (
        <section>
          <h3 className="text-sm font-semibold text-gray-900 mb-4">Bioisosteric Replacements</h3>
          <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
            {bioData.suggestions.map((s, idx) => (
              <div key={idx} className="bg-white rounded-xl border border-gray-200/70 p-4 space-y-3 hover:border-emerald-200 transition-colors">
                <div className="flex items-center justify-between">
                  <div className="flex items-center gap-2 text-sm font-medium text-gray-900">
                    <span className="font-mono text-xs text-gray-500">{s.original_group.split(' ')[0]}</span>
                    <ArrowRight className="w-3.5 h-3.5 text-emerald-600" />
                    <span className="text-emerald-700">{s.replacement}</span>
                  </div>
                  <span className="px-2 py-0.5 bg-blue-50 text-blue-800 border border-blue-200 rounded text-[10px] font-medium uppercase">
                    {s.category}
                  </span>
                </div>
                <p className="text-xs text-gray-600 leading-relaxed">{s.rationale}</p>
              </div>
            ))}
          </div>
        </section>
      )}
    </div>
  );
};

import React, { useEffect, useState } from 'react';
import { Card } from '@/components/ui/Card';
import { useAppStore } from '@/store/useAppStore';
import { LeadOptResponse, BioisostereResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { Sliders, Sparkles, CheckCircle2, ArrowRight } from 'lucide-react';

export const LeadOptimizationPage: React.FC = () => {
  const { smilesInput, targetInput } = useAppStore();
  const [optData, setOptData] = useState<LeadOptResponse | null>(null);
  const [bioData, setBioData] = useState<BioisostereResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  useEffect(() => {
    const fetchData = async () => {
      setLoading(true);
      setError(null);
      try {
        const [optRes, bioRes]: [any, any] = await Promise.all([
          apiClient.post('/optimize-lead', { smiles: smilesInput, target_symbol: targetInput, top_n: 5 }),
          apiClient.post('/suggest-bioisosteres', { smiles: smilesInput }),
        ]);
        setOptData(optRes);
        setBioData(bioRes);
      } catch (err: any) {
        setError(err.message || 'Failed to analyze lead optimization');
      } finally {
        setLoading(false);
      }
    };
    fetchData();
  }, [smilesInput, targetInput]);

  if (loading) {
    return (
      <div className="flex items-center justify-center h-64 text-gray-400 font-mono text-xs">
        <Sparkles className="w-5 h-5 animate-spin mr-2 text-blue-400" /> Executing Matched Pair Transformations & Pareto Optimization...
      </div>
    );
  }

  if (error || !optData) {
    return (
      <Card title="Lead Optimization & SAR Intelligence">
        <p className="text-xs text-red-400 font-mono">{error || 'No optimization candidates available.'}</p>
      </Card>
    );
  }

  return (
    <div className="space-y-6">
      <div>
        <h2 className="text-xl font-bold text-white tracking-tight">Lead Optimization & SAR Intelligence (v3.7)</h2>
        <p className="text-xs text-gray-400 mt-1 font-mono">
          Baseline Score: {optData.baseline.total_score} ({optData.baseline.classification}) | Target: {targetInput}
        </p>
      </div>

      <Card title="Ranked Optimization Candidates" subtitle="Generated via Matched Pair Transformations & Pareto Filtering">
        <div className="overflow-x-auto">
          <table className="w-full text-left border-collapse">
            <thead>
              <tr className="border-b border-[#1f293d] text-[10px] uppercase text-gray-400 font-mono">
                <th className="p-3">Rank</th>
                <th className="p-3">Candidate SMILES</th>
                <th className="p-3">Transformation</th>
                <th className="p-3">Total Score</th>
                <th className="p-3">Delta Score</th>
                <th className="p-3">Pareto Optimal</th>
              </tr>
            </thead>
            <tbody className="divide-y divide-[#1f293d] text-xs font-mono">
              {optData.candidates.map((c) => (
                <tr key={c.rank} className="hover:bg-[#151d30] transition-colors">
                  <td className="p-3 font-bold text-blue-400">#{c.rank}</td>
                  <td className="p-3 text-white font-bold max-w-xs truncate">{c.smiles}</td>
                  <td className="p-3 text-indigo-300 font-semibold">{c.transformation}</td>
                  <td className="p-3 font-bold text-emerald-400">{c.total_score}</td>
                  <td className="p-3 text-emerald-300 font-bold">+{c.delta_score}</td>
                  <td className="p-3">
                    <span className="px-2 py-0.5 rounded text-[10px] bg-emerald-950 border border-emerald-500/30 text-emerald-300">
                      {c.pareto_optimal ? 'Yes' : 'No'}
                    </span>
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </Card>

      {bioData && (
        <Card title="Bioisosteric Replacement Suggestions" subtitle="Functional group replacements with ADMET & potency estimates">
          <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
            {bioData.suggestions.map((s, idx) => (
              <div key={idx} className="p-4 bg-[#090d16] border border-[#1f293d] rounded-xl space-y-2 text-xs font-mono">
                <div className="flex justify-between items-center">
                  <span className="text-gray-400 text-[10px]">{s.original_group}</span>
                  <span className="px-2 py-0.5 rounded text-[10px] bg-blue-900/60 text-blue-300">{s.category}</span>
                </div>
                <div className="flex items-center gap-2 text-sm font-bold text-white">
                  <span>{s.original_group.split(' ')[0]}</span>
                  <ArrowRight className="w-4 h-4 text-blue-400" />
                  <span className="text-emerald-400">{s.replacement}</span>
                </div>
                <p className="text-gray-400 text-[11px] font-sans">{s.rationale}</p>
              </div>
            ))}
          </div>
        </Card>
      )}
    </div>
  );
};

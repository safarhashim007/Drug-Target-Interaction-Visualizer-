import React, { useEffect, useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { MolecularIntelligenceResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { BrainCircuit, CheckCircle2, XCircle, Sparkles, Layers, RefreshCw } from 'lucide-react';

export const MolecularIntelligencePage: React.FC = () => {
  const { smilesInput } = useAppStore();
  const [data, setData] = useState<MolecularIntelligenceResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  const fetchData = async () => {
    if (!smilesInput) return;
    setLoading(true);
    setError(null);
    try {
      const res: any = await apiClient.post('/molecular-intelligence', { smiles: smilesInput });
      setData(res);
    } catch (err: any) {
      setError(err?.response?.data?.error || err?.message || 'Failed to fetch molecular intelligence data');
    } finally {
      setLoading(false);
    }
  };

  useEffect(() => {
    fetchData();
  }, [smilesInput]);

  if (loading) {
    return (
      <div className="flex flex-col items-center justify-center h-72 space-y-3">
        <Sparkles className="w-5 h-5 animate-spin text-emerald-600" />
        <p className="text-sm font-medium text-gray-700">Running Molecular Intelligence Engine…</p>
        <p className="text-xs text-gray-400">Computing QED, drug-likeness filters, and SMARTS patterns</p>
      </div>
    );
  }

  if (error || !data) {
    return (
      <div className="bg-white rounded-xl border border-gray-200/70 p-6">
        <div className="space-y-3">
          <p className="text-sm font-medium text-gray-700">
            {!smilesInput
              ? 'No compound selected. Return to Workspace and run an analysis first.'
              : error || 'No analysis available for current SMILES input.'}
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
      </div>
    );
  }

  return (
    <div className="space-y-8">
      {/* Header */}
      <div>
        <h2 className="text-lg font-semibold text-gray-900">Molecular Intelligence</h2>
        <p className="text-xs text-gray-400 mt-0.5 font-mono">{smilesInput}</p>
      </div>

      {/* QED Score — primary metric */}
      <div className="bg-white rounded-xl border border-gray-200/70 p-5">
        <div className="flex items-center justify-between">
          <div>
            <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-widest mb-1">
              Quantitative Estimate of Drug-Likeness
            </p>
            <p className="text-4xl font-bold text-gray-900 tracking-tight">{data.drug_likeness.qed}</p>
            <p className="text-xs text-gray-500 mt-1">Scale: 0.00 (unfavorable) → 1.00 (optimal)</p>
          </div>
          <div className="text-right">
            <div className="w-14 h-14 rounded-full border-2 border-emerald-200 bg-emerald-50 flex items-center justify-center">
              <BrainCircuit className="w-6 h-6 text-emerald-700" />
            </div>
          </div>
        </div>

        {/* QED bar */}
        <div className="mt-4">
          <div className="h-1.5 bg-gray-100 rounded-full overflow-hidden">
            <div
              className="h-full bg-emerald-500 rounded-full transition-all duration-700"
              style={{ width: `${Math.min(100, Number(data.drug_likeness.qed) * 100)}%` }}
            />
          </div>
        </div>
      </div>

      {/* Drug-likeness filters */}
      <section>
        <h3 className="text-sm font-semibold text-gray-900 mb-4">Drug-Likeness Filters</h3>
        <div className="bg-white rounded-xl border border-gray-200/70 overflow-hidden">
          <div className="divide-y divide-gray-50">
            <div className="flex items-center justify-between px-5 py-3.5 text-sm">
              <span className="text-gray-600">Lipinski Rule of 5</span>
              <span className={`flex items-center gap-1.5 font-semibold ${data.drug_likeness.lipinski.violations <= 1 ? 'text-emerald-700' : 'text-red-700'}`}>
                {data.drug_likeness.lipinski.violations <= 1
                  ? <CheckCircle2 className="w-4 h-4" />
                  : <XCircle className="w-4 h-4" />}
                {data.drug_likeness.lipinski.violations <= 1 ? 'Pass' : 'Fail'}
                <span className="text-gray-400 font-normal text-xs">({data.drug_likeness.lipinski.violations} violations)</span>
              </span>
            </div>
          </div>
        </div>
      </section>

      {/* Functional groups */}
      <section>
        <h3 className="text-sm font-semibold text-gray-900 mb-4">Functional Groups</h3>
        <div className="bg-white rounded-xl border border-gray-200/70 p-5">
          {data.functional_groups && data.functional_groups.length > 0 ? (
            <div className="flex flex-wrap gap-2">
              {data.functional_groups.map((fg) => (
                <span
                  key={fg}
                  className="inline-flex items-center gap-1.5 px-3 py-1.5 bg-emerald-50 border border-emerald-200/70 text-emerald-800 rounded-lg text-xs font-medium"
                >
                  <Layers className="w-3 h-3" />
                  {fg}
                </span>
              ))}
            </div>
          ) : (
            <p className="text-sm text-gray-400 italic">No complex functional groups isolated.</p>
          )}
        </div>
      </section>

      {/* AI Summary */}
      {data.ai_summary && (
        <section>
          <h3 className="text-sm font-semibold text-gray-900 mb-4">Pharmacological Insight</h3>
          <div className="bg-white rounded-xl border border-gray-200/70 p-5">
            <p className="text-sm text-gray-700 leading-relaxed">{data.ai_summary}</p>
          </div>
        </section>
      )}
    </div>
  );
};

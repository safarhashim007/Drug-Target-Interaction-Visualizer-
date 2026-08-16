import React, { useEffect, useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { AffinityResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { Target, Sparkles, RefreshCw, Zap, ShieldCheck, Activity, Dna } from 'lucide-react';

const COMMON_TARGETS = ['EGFR', 'COX2', 'HER2', 'BRAF', 'ACE2', 'ESR1', 'CDK2', 'VEGFR2'];

export const BindingAffinityPage: React.FC = () => {
  const { smilesInput, targetInput, setSmilesInput } = useAppStore();
  const [selectedTarget, setSelectedTarget] = useState(targetInput || 'EGFR');
  const [data, setData] = useState<AffinityResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [customSmiles, setCustomSmiles] = useState(smilesInput || '');

  const fetchAffinity = async (targetSym: string, compoundSmiles?: string) => {
    const query = compoundSmiles !== undefined ? compoundSmiles : (customSmiles || smilesInput);
    if (!query.trim()) return;
    setLoading(true);
    setError(null);
    try {
      const res: any = await apiClient.post('/predict-affinity', {
        smiles: query.trim(),
        target_symbol: targetSym || 'EGFR',
      });
      setData(res);
      if (res?.smiles) {
        setSmilesInput(res.smiles);
      }
    } catch (err: any) {
      setError(err?.response?.data?.error || err?.message || 'Failed to predict binding affinity');
    } finally {
      setLoading(false);
    }
  };

  useEffect(() => {
    if (smilesInput) {
      setCustomSmiles(smilesInput);
      fetchAffinity(selectedTarget, smilesInput);
    }
  }, [smilesInput]);

  const handleTargetChange = (t: string) => {
    setSelectedTarget(t);
    fetchAffinity(t, customSmiles);
  };

  const handleCustomSubmit = (e: React.FormEvent) => {
    e.preventDefault();
    if (customSmiles.trim()) {
      fetchAffinity(selectedTarget, customSmiles.trim());
    }
  };

  const bindingPct = data?.prediction ? Math.round(data.prediction.binding_probability * 100) : 0;

  return (
    <div className="space-y-6 pb-12">
      {/* 1. Header & Target Selector */}
      <div className="glass-panel p-5 space-y-4">
        <div className="flex flex-col sm:flex-row sm:items-center sm:justify-between gap-4">
          <div>
            <div className="flex items-center gap-2">
              <Target className="w-4 h-4 text-emerald-600" />
              <h2 className="text-base font-bold text-gray-900">Binding Affinity Prediction</h2>
            </div>
            <p className="text-xs text-gray-500 mt-0.5">
              Deep affinity scoring, binding probability estimation, and active-site interaction modeling.
            </p>
          </div>

          {/* Target chips */}
          <div className="flex flex-wrap items-center gap-1.5">
            <span className="text-xs text-gray-400 font-medium mr-1">Target:</span>
            {COMMON_TARGETS.map((t) => (
              <button
                key={t}
                onClick={() => handleTargetChange(t)}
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

        {/* Search input bar */}
        <form onSubmit={handleCustomSubmit} className="flex gap-2 pt-2 border-t border-gray-100">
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
            {loading ? 'Calculating…' : 'Predict Affinity'}
          </button>
        </form>
      </div>

      {loading && (
        <div className="glass-panel flex flex-col items-center justify-center h-64 space-y-3">
          <Sparkles className="w-5 h-5 animate-spin text-emerald-600" />
          <p className="text-sm font-semibold text-gray-800">Computing Drug–Target Binding Affinity…</p>
          <p className="text-xs text-gray-400">Evaluating multi-modal binding affinity and probability distribution</p>
        </div>
      )}

      {error && !loading && (
        <div className="glass-panel p-6 space-y-3">
          <p className="text-sm font-medium text-red-700">{error}</p>
          <button
            onClick={() => fetchAffinity(selectedTarget, customSmiles)}
            className="inline-flex items-center gap-1.5 px-3 py-1.5 bg-gray-100 hover:bg-gray-200 text-gray-700 text-xs font-medium rounded-lg transition-colors"
          >
            <RefreshCw className="w-3.5 h-3.5" /> Retry
          </button>
        </div>
      )}

      {!loading && !error && data && (
        <div className="space-y-6 animate-in fade-in duration-300">
          {/* Primary affinity metric cards */}
          <div className="grid grid-cols-1 sm:grid-cols-3 gap-4">
            {/* pKd Card */}
            <div className="glass-panel p-5 flex flex-col justify-between">
              <div>
                <p className="text-[10px] font-bold text-gray-400 uppercase tracking-widest">Affinity Score (pKd)</p>
                <p className="text-4xl font-bold text-gray-900 tracking-tight font-mono mt-2">
                  {data.prediction.affinity_pkd}
                </p>
                <p className="text-xs text-gray-400 mt-1">−log₁₀(Kd) scale</p>
              </div>
              <div className="mt-4">
                <span className="inline-block px-3 py-1 bg-emerald-50 border border-emerald-200 rounded-full text-xs font-semibold text-emerald-800">
                  {data.prediction.classification}
                </span>
              </div>
            </div>

            {/* Binding probability Card */}
            <div className="glass-panel p-5 flex flex-col justify-between">
              <div>
                <p className="text-[10px] font-bold text-gray-400 uppercase tracking-widest">Binding Probability</p>
                <p className="text-4xl font-bold text-gray-900 tracking-tight font-mono mt-2">
                  {bindingPct}<span className="text-2xl text-gray-400 font-normal">%</span>
                </p>
              </div>
              <div className="mt-4">
                <div className="h-2 bg-gray-100 rounded-full overflow-hidden border border-gray-200">
                  <div
                    className="h-full bg-emerald-500 rounded-full transition-all duration-700"
                    style={{ width: `${bindingPct}%` }}
                  />
                </div>
              </div>
            </div>

            {/* Target info Card */}
            <div className="glass-panel p-5 flex flex-col justify-between">
              <div>
                <p className="text-[10px] font-bold text-gray-400 uppercase tracking-widest">Target Protein</p>
                <p className="text-2xl font-bold text-emerald-800 mt-1">{data.protein.symbol}</p>
                <p className="text-xs text-gray-600 mt-1 truncate">{data.protein.name}</p>
              </div>
              <div className="mt-3">
                <span className="px-2.5 py-1 bg-gray-100 border border-gray-200 rounded-md text-[11px] font-mono font-semibold text-gray-700">
                  UniProt: {data.protein.uniprot_id}
                </span>
              </div>
            </div>
          </div>

          {/* Interaction details table */}
          <div className="glass-panel overflow-hidden">
            <div className="px-5 pt-5 pb-3 border-b border-gray-100">
              <h3 className="text-sm font-bold text-gray-900">Interaction & Descriptor Vector Details</h3>
            </div>
            <div className="divide-y divide-gray-50">
              {[
                { label: 'Feature Vector Dimensions', value: `${data.interaction.feature_vector_dim}d` },
                { label: 'Hydrophobic Active Site Match', value: data.interaction.hydrophobic_match ? 'Optimal' : 'Suboptimal' },
                { label: 'Computational Model Architecture', value: data.prediction.model_type },
              ].map(({ label, value }) => (
                <div key={label} className="flex items-center justify-between px-5 py-3.5 text-xs">
                  <span className="text-gray-500 font-medium">{label}</span>
                  <span className="font-semibold text-gray-900 font-mono">{value}</span>
                </div>
              ))}
            </div>
          </div>

          {/* Biological Summary in High-Contrast Glass Card */}
          <div className="glass-panel p-5 sm:p-6 space-y-4 border-2 border-emerald-500/30 bg-gradient-to-br from-white/95 via-emerald-50/30 to-teal-50/20 shadow-md">
            <div className="flex items-center justify-between pb-3 border-b border-emerald-100">
              <div className="flex items-center gap-2">
                <Sparkles className="w-5 h-5 text-emerald-600 stroke-[2.5]" />
                <h3 className="text-base font-bold text-gray-900">Biological & Pharmacological Interpretation</h3>
              </div>
              <span className="px-3 py-1 rounded-full text-xs font-mono font-bold bg-emerald-100 text-emerald-900 border border-emerald-300 shadow-2xs">
                {data.protein.symbol} Engagement
              </span>
            </div>

            <p className="text-[13.5px] text-gray-800 leading-relaxed font-normal">
              {data.summary || (
                `Computational binding affinity scoring indicates a predicted affinity of ${data.prediction.affinity_pkd} pKd with ${bindingPct}% binding probability for human ${data.protein.symbol} (${data.protein.name}). The molecular feature vector demonstrates ${data.interaction.hydrophobic_match ? 'favorable hydrophobic complementarity across active site residue sub-pockets' : 'acceptable active site occupancy with room for side-chain optimization'}, supporting a ${data.prediction.classification.toLowerCase()} target engagement hypothesis.`
              )}
            </p>

            <div className="grid grid-cols-1 sm:grid-cols-3 gap-3 pt-2 border-t border-emerald-100 text-xs">
              <div className="p-3.5 rounded-xl bg-emerald-50/90 border border-emerald-200/90 space-y-1 shadow-2xs">
                <p className="text-[10.5px] text-emerald-800 uppercase font-bold tracking-wider">Affinity Class</p>
                <p className="text-gray-900 font-bold text-xs sm:text-sm">{data.prediction.classification}</p>
              </div>
              <div className="p-3.5 rounded-xl bg-emerald-50/90 border border-emerald-200/90 space-y-1 shadow-2xs">
                <p className="text-[10.5px] text-emerald-800 uppercase font-bold tracking-wider">Binding Probability</p>
                <p className="text-gray-900 font-bold text-xs sm:text-sm">{bindingPct}% Confidence</p>
              </div>
              <div className="p-3.5 rounded-xl bg-emerald-50/90 border border-emerald-200/90 space-y-1 shadow-2xs">
                <p className="text-[10.5px] text-emerald-800 uppercase font-bold tracking-wider">Receptor Subtype</p>
                <p className="text-gray-900 font-bold text-xs sm:text-sm">{data.protein.family || 'Kinase / Receptor'}</p>
              </div>
            </div>
          </div>
        </div>
      )}
    </div>
  );
};

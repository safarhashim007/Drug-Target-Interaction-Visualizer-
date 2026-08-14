import React, { useEffect, useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { AffinityResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { Target, Sparkles, RefreshCw } from 'lucide-react';

const COMMON_TARGETS = ['EGFR', 'COX2', 'HER2', 'BRAF', 'ACE2', 'ESR1', 'CDK2', 'VEGFR2'];

export const BindingAffinityPage: React.FC = () => {
  const { smilesInput, targetInput } = useAppStore();
  const [selectedTarget, setSelectedTarget] = useState(targetInput || 'EGFR');
  const [data, setData] = useState<AffinityResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  const fetchAffinity = async (targetSym: string) => {
    if (!smilesInput) return;
    setLoading(true);
    setError(null);
    try {
      const res: any = await apiClient.post('/predict-affinity', {
        smiles: smilesInput,
        target_symbol: targetSym || 'EGFR',
      });
      setData(res);
    } catch (err: any) {
      setError(err?.response?.data?.error || err?.message || 'Failed to predict binding affinity');
    } finally {
      setLoading(false);
    }
  };

  useEffect(() => {
    fetchAffinity(selectedTarget);
  }, [smilesInput, selectedTarget]);

  if (loading) {
    return (
      <div className="flex flex-col items-center justify-center h-72 space-y-3">
        <Sparkles className="w-5 h-5 animate-spin text-emerald-600" />
        <p className="text-sm font-medium text-gray-700">Computing Drug–Target Binding Affinity…</p>
        <p className="text-xs text-gray-400">Evaluating multi-modal binding affinity and probability distribution</p>
      </div>
    );
  }

  if (error || !data) {
    return (
      <div className="bg-white rounded-xl border border-gray-200/70 p-6 space-y-3">
        <p className="text-sm font-medium text-gray-700">
          {!smilesInput
            ? 'No compound selected. Return to Workspace and run an analysis first.'
            : error || 'No affinity prediction available.'}
        </p>
        {smilesInput && error && (
          <button
            onClick={() => fetchAffinity(selectedTarget)}
            className="inline-flex items-center gap-1.5 px-3 py-1.5 bg-gray-100 hover:bg-gray-200 text-gray-700 text-xs font-medium rounded-lg transition-colors"
          >
            <RefreshCw className="w-3.5 h-3.5" /> Retry
          </button>
        )}
      </div>
    );
  }

  const { protein, prediction, interaction } = data;
  const bindingPct = Math.round(prediction.binding_probability * 100);

  return (
    <div className="space-y-8">
      {/* Header */}
      <div className="flex flex-col sm:flex-row sm:items-center sm:justify-between gap-4">
        <div>
          <h2 className="text-lg font-semibold text-gray-900">Binding Affinity Prediction</h2>
          <p className="text-xs text-gray-400 mt-0.5 font-mono">{smilesInput}</p>
        </div>

        {/* Target chips */}
        <div className="flex flex-wrap items-center gap-1.5">
          <span className="text-xs text-gray-400 mr-1">Target</span>
          {COMMON_TARGETS.map((t) => (
            <button
              key={t}
              onClick={() => setSelectedTarget(t)}
              className={`px-2.5 py-1 rounded-md text-xs font-mono font-medium transition-colors ${
                selectedTarget.toUpperCase() === t.toUpperCase()
                  ? 'bg-emerald-700 text-white'
                  : 'bg-white border border-gray-200 text-gray-600 hover:border-emerald-300 hover:text-emerald-800'
              }`}
            >
              {t}
            </button>
          ))}
        </div>
      </div>

      {/* Primary affinity metric */}
      <div className="grid grid-cols-1 sm:grid-cols-3 gap-4">
        {/* pKd */}
        <div className="sm:col-span-1 bg-white rounded-xl border border-gray-200/70 p-5">
          <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-widest mb-2">Affinity Score (pKd)</p>
          <p className="text-5xl font-bold text-gray-900 tracking-tight">{prediction.affinity_pkd}</p>
          <p className="text-xs text-gray-400 mt-1">−log₁₀(Kd)</p>
          <span className="inline-block mt-3 px-3 py-1 bg-emerald-50 border border-emerald-200 rounded-full text-xs font-medium text-emerald-800">
            {prediction.classification}
          </span>
        </div>

        {/* Binding probability */}
        <div className="sm:col-span-1 bg-white rounded-xl border border-gray-200/70 p-5">
          <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-widest mb-2">Binding Probability</p>
          <p className="text-5xl font-bold text-gray-900 tracking-tight">{bindingPct}<span className="text-2xl text-gray-400">%</span></p>
          <div className="mt-4 h-1.5 bg-gray-100 rounded-full overflow-hidden">
            <div
              className="h-full bg-emerald-500 rounded-full transition-all duration-700"
              style={{ width: `${bindingPct}%` }}
            />
          </div>
        </div>

        {/* Target info */}
        <div className="sm:col-span-1 bg-white rounded-xl border border-gray-200/70 p-5">
          <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-widest mb-2">Target Protein</p>
          <p className="text-2xl font-bold text-emerald-800">{protein.symbol}</p>
          <p className="text-sm text-gray-600 mt-1">{protein.name}</p>
          <p className="text-xs text-gray-400 font-mono mt-1">{protein.uniprot_id}</p>
        </div>
      </div>

      {/* Interaction details */}
      <div className="bg-white rounded-xl border border-gray-200/70 overflow-hidden">
        <div className="px-5 pt-5 pb-3">
          <h3 className="text-sm font-semibold text-gray-900">Interaction Details</h3>
        </div>
        <div className="divide-y divide-gray-50">
          {[
            { label: 'Feature Vector Dimensions', value: `${interaction.feature_vector_dim}d` },
            { label: 'Hydrophobic Match', value: interaction.hydrophobic_match ? 'Yes' : 'No' },
            { label: 'Model Type', value: prediction.model_type },
          ].map(({ label, value }) => (
            <div key={label} className="flex items-center justify-between px-5 py-3 text-sm">
              <span className="text-gray-500">{label}</span>
              <span className="font-medium text-gray-900 font-mono">{value}</span>
            </div>
          ))}
        </div>
      </div>

      {/* Biological Summary */}
      {data.summary && (
        <section>
          <h3 className="text-sm font-semibold text-gray-900 mb-3">Biological Interpretation</h3>
          <div className="bg-white rounded-xl border border-gray-200/70 p-5">
            <p className="text-sm text-gray-700 leading-relaxed">{data.summary}</p>
          </div>
        </section>
      )}
    </div>
  );
};

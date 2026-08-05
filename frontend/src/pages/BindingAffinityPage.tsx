import React, { useEffect, useState } from 'react';
import { Card } from '@/components/ui/Card';
import { useAppStore } from '@/store/useAppStore';
import { AffinityResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { Target, Sparkles, ShieldCheck, Zap } from 'lucide-react';

export const BindingAffinityPage: React.FC = () => {
  const { smilesInput, targetInput } = useAppStore();
  const [data, setData] = useState<AffinityResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  useEffect(() => {
    const fetchData = async () => {
      setLoading(true);
      setError(null);
      try {
        const res: any = await apiClient.post('/predict-affinity', {
          smiles: smilesInput,
          target_symbol: targetInput,
        });
        setData(res);
      } catch (err: any) {
        setError(err.message || 'Failed to predict binding affinity');
      } finally {
        setLoading(false);
      }
    };
    fetchData();
  }, [smilesInput, targetInput]);

  if (loading) {
    return (
      <div className="flex items-center justify-center h-64 text-gray-400 font-mono text-xs">
        <Sparkles className="w-5 h-5 animate-spin mr-2 text-indigo-400" /> Computing Drug–Target Joint Feature Vectors...
      </div>
    );
  }

  if (error || !data) {
    return (
      <Card title="Binding Affinity Prediction">
        <p className="text-xs text-red-400 font-mono">{error || 'No affinity prediction available.'}</p>
      </Card>
    );
  }

  const { protein, prediction, interaction } = data;

  return (
    <div className="space-y-6">
      <div>
        <h2 className="text-xl font-bold text-white tracking-tight">Drug–Target Binding Affinity Prediction</h2>
        <p className="text-xs text-gray-400 mt-1 font-mono">
          Compound: {smilesInput} | Target: {targetInput}
        </p>
      </div>

      <div className="grid grid-cols-1 md:grid-cols-3 gap-6">
        <Card title="Target Protein Info" subtitle="UniProt & Gene Registration">
          <div className="space-y-3 font-mono text-xs">
            <div>
              <p className="text-gray-500 text-[10px]">Gene Symbol</p>
              <p className="text-lg font-bold text-indigo-400 mt-0.5">{protein.symbol}</p>
            </div>
            <div>
              <p className="text-gray-500 text-[10px]">Protein Name</p>
              <p className="text-gray-200 mt-0.5">{protein.name}</p>
            </div>
            <div>
              <p className="text-gray-500 text-[10px]">UniProt Accession</p>
              <p className="text-gray-200 mt-0.5">{protein.uniprot_id}</p>
            </div>
          </div>
        </Card>

        <Card title="Affinity Score (pKd)" subtitle="1172d Joint Vector Scoring">
          <div className="text-center py-4">
            <p className="text-5xl font-extrabold text-white tracking-tight">{prediction.affinity_pkd}</p>
            <p className="text-xs text-indigo-400 font-semibold mt-2">pKd (-log10 Kd)</p>
            <div className="mt-4 inline-block px-3 py-1 bg-indigo-950/80 border border-indigo-500/30 rounded-full text-xs font-semibold text-indigo-300">
              {prediction.classification}
            </div>
          </div>
        </Card>

        <Card title="Binding Probability & Confidence" subtitle="Model Provenance Metadata">
          <div className="space-y-4">
            <div>
              <div className="flex justify-between text-xs mb-1">
                <span className="text-gray-400">Binding Probability</span>
                <span className="font-bold text-white">{(prediction.binding_probability * 100).toFixed(0)}%</span>
              </div>
              <div className="w-full bg-[#090d16] h-2 rounded-full overflow-hidden">
                <div
                  className="bg-indigo-500 h-full rounded-full transition-all"
                  style={{ width: `${prediction.binding_probability * 100}%` }}
                ></div>
              </div>
            </div>

            <div className="p-3 bg-[#090d16] border border-[#1f293d] rounded-lg text-xs space-y-1 font-mono">
              <div className="flex justify-between text-[11px]">
                <span className="text-gray-500">Feature Dimensions</span>
                <span className="text-gray-300">{interaction.feature_vector_dim}d</span>
              </div>
              <div className="flex justify-between text-[11px]">
                <span className="text-gray-500">Hydrophobic Match</span>
                <span className="text-emerald-400">{interaction.hydrophobic_match ? 'Yes' : 'No'}</span>

              </div>
              <div className="flex justify-between text-[11px]">
                <span className="text-gray-500">Model Type</span>
                <span className="text-indigo-300">{prediction.model_type}</span>
              </div>
            </div>
          </div>
        </Card>
      </div>
    </div>
  );
};

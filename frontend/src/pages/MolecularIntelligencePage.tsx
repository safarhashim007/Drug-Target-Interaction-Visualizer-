import React, { useEffect, useState } from 'react';
import { Card } from '@/components/ui/Card';
import { useAppStore } from '@/store/useAppStore';
import { MolecularIntelligenceResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { BrainCircuit, CheckCircle2, AlertTriangle, Sparkles, Layers } from 'lucide-react';

export const MolecularIntelligencePage: React.FC = () => {
  const { smilesInput } = useAppStore();
  const [data, setData] = useState<MolecularIntelligenceResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  useEffect(() => {
    const fetchData = async () => {
      setLoading(true);
      setError(null);
      try {
        const res: any = await apiClient.post('/molecular-intelligence', { smiles: smilesInput });
        setData(res);
      } catch (err: any) {
        setError(err.message || 'Failed to fetch molecular intelligence data');
      } finally {
        setLoading(false);
      }
    };
    fetchData();
  }, [smilesInput]);

  if (loading) {
    return (
      <div className="flex items-center justify-center h-64 text-gray-400 font-mono text-xs">
        <Sparkles className="w-5 h-5 animate-spin mr-2 text-blue-400" /> Executing RDKit Molecular Intelligence Engine...
      </div>
    );
  }

  if (error || !data) {
    return (
      <Card title="Molecular Intelligence Analysis">
        <p className="text-xs text-red-400 font-mono">{error || 'No analysis available for current SMILES input.'}</p>
      </Card>
    );
  }

  return (
    <div className="space-y-6">
      <div>
        <h2 className="text-xl font-bold text-white tracking-tight">Molecular Intelligence & Drug-Likeness</h2>
        <p className="text-xs text-gray-400 mt-1 font-mono">Query SMILES: {smilesInput}</p>
      </div>

      <div className="grid grid-cols-1 lg:grid-cols-3 gap-6">
        <Card title="QED & Drug-Likeness Scores" subtitle="Lipinski, Veber & Ghose filters">
          <div className="space-y-4">
            <div className="p-4 bg-[#090d16] border border-[#1f293d] rounded-xl flex items-center justify-between">
              <div>
                <p className="text-xs text-gray-400">Quantitative Estimate of Drug-Likeness (QED)</p>
                <p className="text-3xl font-bold text-white mt-1">{data.drug_likeness.qed}</p>
              </div>
              <div className="w-12 h-12 rounded-full bg-blue-900/40 border border-blue-500/40 flex items-center justify-center font-bold text-blue-400 text-sm">
                QED
              </div>
            </div>

            <div className="space-y-2 text-xs">
              <div className="p-3 bg-[#090d16] border border-[#1f293d] rounded-lg flex justify-between items-center">
                <span>Lipinski Rule of 5</span>
                <span className="flex items-center gap-1 font-semibold text-emerald-400">
                  <CheckCircle2 className="w-3.5 h-3.5" /> Passes ({data.drug_likeness.lipinski.violations} Violations)
                </span>
              </div>
            </div>
          </div>
        </Card>

        <Card className="lg:col-span-2" title="Detected Functional Groups" subtitle="SMARTS pattern matching">
          <div className="flex flex-wrap gap-2">
            {data.functional_groups.map((fg) => (
              <span
                key={fg}
                className="px-3 py-1.5 bg-blue-950/60 border border-blue-500/30 text-blue-300 rounded-lg text-xs font-semibold flex items-center gap-1.5"
              >
                <Layers className="w-3.5 h-3.5 text-blue-400" />
                {fg}
              </span>
            ))}
          </div>

          <div className="mt-6 pt-4 border-t border-[#1f293d]">
            <h4 className="text-xs font-semibold text-gray-300 mb-2">Deterministic Scientific Summary</h4>
            <p className="text-xs text-gray-400 leading-relaxed font-sans bg-[#090d16] p-3.5 rounded-lg border border-[#1f293d]">
              {data.ai_summary}
            </p>
          </div>
        </Card>
      </div>
    </div>
  );
};

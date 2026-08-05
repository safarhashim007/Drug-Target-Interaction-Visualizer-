import React, { useEffect, useState } from 'react';
import { Card } from '@/components/ui/Card';
import { useAppStore } from '@/store/useAppStore';
import { ScreeningResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { Filter, Sparkles, Download } from 'lucide-react';

export const VirtualScreeningPage: React.FC = () => {
  const { smilesInput } = useAppStore();
  const [data, setData] = useState<ScreeningResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  useEffect(() => {
    const fetchData = async () => {
      setLoading(true);
      setError(null);
      try {
        const res: any = await apiClient.post('/screen-targets', {
          smiles: smilesInput,
          top_n: 10,
        });
        setData(res);
      } catch (err: any) {
        setError(err.message || 'Failed to screen targets');
      } finally {
        setLoading(false);
      }
    };
    fetchData();
  }, [smilesInput]);

  if (loading) {
    return (
      <div className="flex items-center justify-center h-64 text-gray-400 font-mono text-xs">
        <Sparkles className="w-5 h-5 animate-spin mr-2 text-blue-400" /> Screening 50 Curated Target Proteins in Thread Pool...
      </div>
    );
  }

  if (error || !data) {
    return (
      <Card title="Multi-Target Virtual Screening">
        <p className="text-xs text-red-400 font-mono">{error || 'No screening hits available.'}</p>
      </Card>
    );
  }

  return (
    <div className="space-y-6">
      <div className="flex justify-between items-start">
        <div>
          <h2 className="text-xl font-bold text-white tracking-tight">Multi-Target Virtual Screening Panel</h2>
          <p className="text-xs text-gray-400 mt-1 font-mono">
            Screened 50 Curated Target Panel | Molecule: {smilesInput}
          </p>
        </div>
      </div>

      <Card title="Top Target Hits Ranking" subtitle="Sorted by predicted affinity (pKd)">
        <div className="overflow-x-auto">
          <table className="w-full text-left border-collapse">
            <thead>
              <tr className="border-b border-[#1f293d] text-[10px] uppercase text-gray-400 font-mono">
                <th className="p-3">Rank</th>
                <th className="p-3">Symbol</th>
                <th className="p-3">Full Name</th>
                <th className="p-3">UniProt</th>
                <th className="p-3">Family</th>
                <th className="p-3">Affinity (pKd)</th>
                <th className="p-3">Classification</th>
              </tr>
            </thead>
            <tbody className="divide-y divide-[#1f293d] text-xs font-mono">
              {data.top_targets.map((target) => (
                <tr key={target.symbol} className="hover:bg-[#151d30] transition-colors">
                  <td className="p-3 font-bold text-blue-400">#{target.rank}</td>
                  <td className="p-3 text-white font-bold">{target.symbol}</td>
                  <td className="p-3 text-gray-300">{target.full_name}</td>
                  <td className="p-3 text-gray-400">{target.uniprot_id}</td>
                  <td className="p-3 text-gray-400">{target.family}</td>
                  <td className="p-3 font-bold text-emerald-400">{target.affinity}</td>
                  <td className="p-3">
                    <span className="px-2 py-0.5 rounded text-[10px] bg-blue-950 border border-blue-500/30 text-blue-300">
                      {target.classification}
                    </span>
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </Card>

      <Card title="Polypharmacology Executive Summary" subtitle="Cross-target binding distribution">
        <p className="text-xs text-gray-300 leading-relaxed font-sans bg-[#090d16] p-4 rounded-xl border border-[#1f293d]">
          {data.polypharmacology_summary}
        </p>
      </Card>
    </div>
  );
};

import React, { useEffect, useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { ScreeningResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { Sparkles, Download, RefreshCw } from 'lucide-react';

export const VirtualScreeningPage: React.FC = () => {
  const { smilesInput } = useAppStore();
  const [data, setData] = useState<ScreeningResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  const fetchData = async () => {
    if (!smilesInput) return;
    setLoading(true);
    setError(null);
    try {
      const res: any = await apiClient.post('/screen-targets', {
        smiles: smilesInput,
        top_n: 10,
      });
      setData(res);
    } catch (err: any) {
      setError(err?.response?.data?.error || err?.message || 'Failed to screen targets');
    } finally {
      setLoading(false);
    }
  };

  useEffect(() => {
    fetchData();
  }, [smilesInput]);

  const handleExportCsv = async () => {
    if (!smilesInput) return;
    try {
      const res = await fetch(`/api/v1/screen-targets?format=csv`, {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ smiles: smilesInput, top_n: 50 }),
      });
      const blob = await res.blob();
      const url = window.URL.createObjectURL(blob);
      const a = document.createElement('a');
      a.href = url;
      a.download = 'virtual_screening_targets.csv';
      a.click();
    } catch (err) {
      console.error('Export CSV failed', err);
    }
  };

  const getClassColor = (cls: string) => {
    const lower = (cls || '').toLowerCase();
    if (lower.includes('strong')) return 'bg-emerald-50 text-emerald-800 border border-emerald-200';
    if (lower.includes('moderate')) return 'bg-blue-50 text-blue-800 border border-blue-200';
    if (lower.includes('weak')) return 'bg-amber-50 text-amber-800 border border-amber-200';
    return 'bg-gray-100 text-gray-700 border border-gray-200';
  };

  if (loading) {
    return (
      <div className="flex flex-col items-center justify-center h-72 space-y-3">
        <Sparkles className="w-5 h-5 animate-spin text-emerald-600" />
        <p className="text-sm font-medium text-gray-700">Screening 50-Target Panel…</p>
        <p className="text-xs text-gray-400">Computing joint vectors and ranking high-affinity interactions</p>
      </div>
    );
  }

  if (error || !data) {
    return (
      <div className="bg-white rounded-xl border border-gray-200/70 p-6 space-y-3">
        <p className="text-sm font-medium text-gray-700">
          {!smilesInput
            ? 'No compound selected. Return to Workspace and run an analysis first.'
            : error || 'No screening hits available.'}
        </p>
        {smilesInput && error && (
          <button
            onClick={fetchData}
            className="inline-flex items-center gap-1.5 px-3 py-1.5 bg-gray-100 hover:bg-gray-200 text-gray-700 text-xs font-medium rounded-lg transition-colors"
          >
            <RefreshCw className="w-3.5 h-3.5" /> Retry Screening
          </button>
        )}
      </div>
    );
  }

  return (
    <div className="space-y-8">
      {/* Header */}
      <div className="flex items-center justify-between">
        <div>
          <h2 className="text-lg font-semibold text-gray-900">Virtual Screening</h2>
          <p className="text-xs text-gray-400 mt-0.5 font-mono">{smilesInput}</p>
        </div>
        <button
          onClick={handleExportCsv}
          className="inline-flex items-center gap-1.5 px-3 py-2 bg-white border border-gray-200 hover:bg-gray-50 text-gray-700 text-xs font-medium rounded-lg transition-colors"
        >
          <Download className="w-3.5 h-3.5 text-emerald-600" /> Export CSV
        </button>
      </div>

      {/* Results table */}
      <div className="bg-white rounded-xl border border-gray-200/70 overflow-hidden">
        <div className="px-5 pt-5 pb-3">
          <h3 className="text-sm font-semibold text-gray-900">Top Target Hits</h3>
          <p className="text-xs text-gray-400 mt-0.5">Sorted by predicted binding affinity (pKd)</p>
        </div>
        <div className="overflow-x-auto">
          <table className="w-full text-left">
            <thead>
              <tr className="border-t border-b border-gray-100 text-[10px] uppercase tracking-widest text-gray-400 bg-gray-50/60">
                <th className="px-5 py-3 font-semibold">Rank</th>
                <th className="px-5 py-3 font-semibold">Symbol</th>
                <th className="px-5 py-3 font-semibold">Target Name</th>
                <th className="px-5 py-3 font-semibold">UniProt</th>
                <th className="px-5 py-3 font-semibold">Family</th>
                <th className="px-5 py-3 font-semibold">Affinity (pKd)</th>
                <th className="px-5 py-3 font-semibold">Classification</th>
              </tr>
            </thead>
            <tbody className="divide-y divide-gray-50">
              {data.top_targets.map((target) => (
                <tr key={target.symbol} className="hover:bg-gray-50/60 transition-colors text-sm">
                  <td className="px-5 py-3 font-semibold text-emerald-700 font-mono">#{target.rank}</td>
                  <td className="px-5 py-3 font-semibold text-gray-900 font-mono">{target.symbol}</td>
                  <td className="px-5 py-3 text-gray-600">{target.full_name}</td>
                  <td className="px-5 py-3 text-gray-400 font-mono text-xs">{target.uniprot_id}</td>
                  <td className="px-5 py-3 text-gray-500">{target.family}</td>
                  <td className="px-5 py-3 font-semibold text-emerald-800 font-mono">{target.affinity}</td>
                  <td className="px-5 py-3">
                    <span className={`inline-block px-2.5 py-0.5 rounded-full text-xs font-medium ${getClassColor(target.classification)}`}>
                      {target.classification}
                    </span>
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </div>

      {/* Polypharmacology summary */}
      {data.polypharmacology_summary && (
        <section>
          <h3 className="text-sm font-semibold text-gray-900 mb-3">Polypharmacology Summary</h3>
          <div className="bg-white rounded-xl border border-gray-200/70 p-5">
            <p className="text-sm text-gray-700 leading-relaxed">{data.polypharmacology_summary}</p>
          </div>
        </section>
      )}
    </div>
  );
};

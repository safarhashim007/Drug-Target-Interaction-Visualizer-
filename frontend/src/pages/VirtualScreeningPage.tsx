import React, { useEffect, useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { ScreeningResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { Sparkles, Download, RefreshCw, Filter, Target, Zap } from 'lucide-react';

export const VirtualScreeningPage: React.FC = () => {
  const { smilesInput, setSmilesInput, recordScreening } = useAppStore();
  const [customSmiles, setCustomSmiles] = useState(smilesInput || '');
  const [data, setData] = useState<ScreeningResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  const fetchData = async (query?: string) => {
    const input = query !== undefined ? query : (customSmiles || smilesInput);
    if (!input.trim()) return;
    setLoading(true);
    setError(null);
    try {
      const res: any = await apiClient.post('/screen-targets', {
        smiles: input.trim(),
        top_n: 10,
      });
      setData(res);
      if (res?.smiles) {
        setSmilesInput(res.smiles);
      }
      recordScreening(input, res?.results?.length || 50);
    } catch (err: any) {
      setError(err?.response?.data?.error || err?.message || 'Failed to screen targets');
    } finally {
      setLoading(false);
    }
  };

  useEffect(() => {
    if (smilesInput) {
      setCustomSmiles(smilesInput);
      fetchData(smilesInput);
    }
  }, [smilesInput]);

  const handleCustomSubmit = (e: React.FormEvent) => {
    e.preventDefault();
    if (customSmiles.trim()) {
      fetchData(customSmiles.trim());
    }
  };

  const handleExportCsv = async () => {
    const input = customSmiles || smilesInput || 'Aspirin';
    try {
      const res = await fetch(`/api/v1/screen-targets?format=csv`, {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ smiles: input, top_n: 50 }),
      });
      const blob = await res.blob();
      const url = window.URL.createObjectURL(blob);
      const a = document.createElement('a');
      a.href = url;
      a.download = `${input}_virtual_screening.csv`;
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

  return (
    <div className="space-y-6 pb-12">
      {/* 1. Header & Input Search Bar */}
      <div className="glass-panel p-5 space-y-4">
        <div className="flex flex-col sm:flex-row sm:items-center sm:justify-between gap-4">
          <div>
            <div className="flex items-center gap-2">
              <Filter className="w-4 h-4 text-emerald-600" />
              <h2 className="text-base font-bold text-gray-900">Virtual Screening & Off-Target Profiling</h2>
            </div>
            <p className="text-xs text-gray-500 mt-0.5">
              Screen molecule against 50+ validated kinase and receptor panels to detect polypharmacology.
            </p>
          </div>

          <button
            onClick={handleExportCsv}
            className="inline-flex items-center gap-1.5 px-3.5 py-2 bg-white/90 border border-gray-200/90 hover:bg-white text-gray-700 text-xs font-semibold rounded-xl shadow-2xs transition-all"
          >
            <Download className="w-3.5 h-3.5 text-emerald-600" /> Export CSV
          </button>
        </div>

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
            {loading ? 'Screening…' : 'Screen Targets'}
          </button>
        </form>
      </div>

      {loading && (
        <div className="glass-panel flex flex-col items-center justify-center h-64 space-y-3">
          <Sparkles className="w-5 h-5 animate-spin text-emerald-600" />
          <p className="text-sm font-semibold text-gray-800">Screening Multi-Target Panel…</p>
          <p className="text-xs text-gray-400">Computing joint vectors and ranking high-affinity biological interactions</p>
        </div>
      )}

      {error && !loading && (
        <div className="glass-panel p-6 space-y-3">
          <p className="text-sm font-medium text-red-700">{error}</p>
          <button
            onClick={() => fetchData(customSmiles)}
            className="inline-flex items-center gap-1.5 px-3 py-1.5 bg-gray-100 hover:bg-gray-200 text-gray-700 text-xs font-medium rounded-lg transition-colors"
          >
            <RefreshCw className="w-3.5 h-3.5" /> Retry Screening
          </button>
        </div>
      )}

      {!loading && !error && data && (
        <div className="space-y-6 animate-in fade-in duration-300">
          {/* Top Target Hits Table in glass-panel */}
          <div className="glass-panel overflow-hidden">
            <div className="px-5 pt-5 pb-3 border-b border-gray-100/80">
              <h3 className="text-sm font-bold text-gray-900">Top Target Hits Panel</h3>
              <p className="text-xs text-gray-400 mt-0.5">Ranked by predicted affinity (pKd) and target safety profile</p>
            </div>
            <div className="overflow-x-auto">
              <table className="w-full text-left">
                <thead>
                  <tr className="border-b border-gray-100 text-[10px] uppercase tracking-widest text-gray-400 bg-gray-50/50">
                    <th className="px-5 py-3 font-bold">Rank</th>
                    <th className="px-5 py-3 font-bold">Symbol</th>
                    <th className="px-5 py-3 font-bold">Target Name</th>
                    <th className="px-5 py-3 font-bold">UniProt ID</th>
                    <th className="px-5 py-3 font-bold">Protein Family</th>
                    <th className="px-5 py-3 font-bold">Affinity (pKd)</th>
                    <th className="px-5 py-3 font-bold">Classification</th>
                  </tr>
                </thead>
                <tbody className="divide-y divide-gray-50">
                  {data.top_targets.map((target) => (
                    <tr key={target.symbol} className="hover:bg-white/80 transition-colors text-xs">
                      <td className="px-5 py-3.5 font-bold text-emerald-700 font-mono">#{target.rank}</td>
                      <td className="px-5 py-3.5 font-bold text-gray-900 font-mono">{target.symbol}</td>
                      <td className="px-5 py-3.5 text-gray-700">{target.full_name}</td>
                      <td className="px-5 py-3.5 text-gray-400 font-mono text-[11px]">{target.uniprot_id}</td>
                      <td className="px-5 py-3.5 text-gray-500">{target.family}</td>
                      <td className="px-5 py-3.5 font-bold text-emerald-800 font-mono text-sm">{target.affinity}</td>
                      <td className="px-5 py-3.5">
                        <span className={`inline-block px-2.5 py-0.5 rounded-full text-[11px] font-semibold ${getClassColor(target.classification)}`}>
                          {target.classification}
                        </span>
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </div>

          {/* Polypharmacology Summary in High-Contrast Glass Card */}
          {data.polypharmacology_summary && (
            <div className="glass-panel p-5 sm:p-6 space-y-3 border-2 border-emerald-500/30 bg-gradient-to-br from-white/95 via-emerald-50/30 to-teal-50/20 shadow-md">
              <div className="flex items-center gap-2 pb-2 border-b border-emerald-100">
                <Sparkles className="w-5 h-5 text-emerald-600 stroke-[2.5]" />
                <h3 className="text-base font-bold text-gray-900">Polypharmacology & Off-Target Selectivity Summary</h3>
              </div>
              <p className="text-[13.5px] text-gray-800 leading-relaxed font-normal">{data.polypharmacology_summary}</p>
            </div>
          )}
        </div>
      )}
    </div>
  );
};

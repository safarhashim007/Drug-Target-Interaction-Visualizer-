import React, { useEffect, useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { RepurposingResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { Sparkles, RefreshCw, Search, Download } from 'lucide-react';

export const DrugRepurposingPage: React.FC = () => {
  const { smilesInput } = useAppStore();
  const [queryDrug, setQueryDrug] = useState(smilesInput || '');
  const [data, setData] = useState<RepurposingResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  const fetchRepurposing = async (drugName: string) => {
    const input = drugName.trim();
    if (!input) return;
    setLoading(true);
    setError(null);
    try {
      const res: any = await apiClient.post('/repurpose-drug', {
        drug: input,
        drug_input: input,
        top_n: 5,
      });
      setData(res);
    } catch (err: any) {
      setError(err?.response?.data?.error || err?.message || 'Failed to analyze drug repurposing');
    } finally {
      setLoading(false);
    }
  };

  useEffect(() => {
    if (smilesInput) {
      fetchRepurposing(smilesInput);
    }
  }, [smilesInput]);

  const handleSearch = (e: React.FormEvent) => {
    e.preventDefault();
    if (queryDrug.trim()) {
      fetchRepurposing(queryDrug);
    }
  };

  const handleExportCsv = async () => {
    const input = queryDrug.trim() || 'Aspirin';
    try {
      const res = await fetch(`/api/v1/repurpose-drug?format=csv`, {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ drug: input, top_n: 20 }),
      });
      const blob = await res.blob();
      const url = window.URL.createObjectURL(blob);
      const a = document.createElement('a');
      a.href = url;
      a.download = `${input}_repurposing.csv`;
      a.click();
    } catch (err) {
      console.error('Export CSV failed', err);
    }
  };

  if (loading) {
    return (
      <div className="flex flex-col items-center justify-center h-72 space-y-3">
        <Sparkles className="w-5 h-5 animate-spin text-emerald-600" />
        <p className="text-sm font-medium text-gray-700">Computing Disease Ranking Ensemble…</p>
        <p className="text-xs text-gray-400">Traversing Knowledge Graph across targets, pathways, and clinical indications</p>
      </div>
    );
  }

  if (error || !data) {
    return (
      <div className="space-y-6">
        <div>
          <h2 className="text-lg font-semibold text-gray-900">Drug Repurposing</h2>
        </div>
        {/* Search even in error state */}
        <div className="bg-white rounded-xl border border-gray-200/70 p-5">
          <form onSubmit={handleSearch} className="flex items-center gap-3">
            <div className="relative flex-1 max-w-sm">
              <Search className="w-4 h-4 text-gray-400 absolute left-3 top-1/2 -translate-y-1/2" />
              <input
                type="text"
                value={queryDrug}
                onChange={(e) => setQueryDrug(e.target.value)}
                placeholder="Drug name or SMILES…"
                className="w-full bg-gray-50 border border-gray-200 rounded-lg pl-9 pr-3 py-2 text-sm text-gray-900 focus:outline-none focus:border-emerald-500"
              />
            </div>
            <button type="submit" className="px-4 py-2 bg-emerald-700 hover:bg-emerald-800 text-white text-sm font-medium rounded-lg transition-colors">
              Analyze
            </button>
          </form>
        </div>
        <div className="bg-white rounded-xl border border-gray-200/70 p-6 space-y-3">
          <p className="text-sm font-medium text-gray-700">
            {error || 'No repurposing candidate rankings available.'}
          </p>
          <button
            onClick={() => fetchRepurposing(queryDrug)}
            className="inline-flex items-center gap-1.5 px-3 py-1.5 bg-gray-100 hover:bg-gray-200 text-gray-700 text-xs font-medium rounded-lg transition-colors"
          >
            <RefreshCw className="w-3.5 h-3.5" /> Retry
          </button>
        </div>
      </div>
    );
  }

  const { drug, candidate_diseases, summary } = data;

  return (
    <div className="space-y-8">
      {/* Header */}
      <div className="flex flex-col sm:flex-row sm:items-center sm:justify-between gap-4">
        <div>
          <h2 className="text-lg font-semibold text-gray-900">Drug Repurposing</h2>
          <p className="text-xs text-gray-400 mt-0.5 font-mono">
            {drug.name} {drug.mechanism && `· ${drug.mechanism}`}
          </p>
        </div>
        <div className="flex items-center gap-3">
          <form onSubmit={handleSearch} className="flex items-center gap-2">
            <div className="relative">
              <Search className="w-3.5 h-3.5 text-gray-400 absolute left-2.5 top-1/2 -translate-y-1/2" />
              <input
                type="text"
                value={queryDrug}
                onChange={(e) => setQueryDrug(e.target.value)}
                placeholder="Drug or SMILES…"
                className="pl-8 pr-3 py-1.5 text-sm bg-white border border-gray-200 rounded-lg text-gray-900 focus:outline-none focus:border-emerald-500 w-44"
              />
            </div>
            <button type="submit" className="px-3 py-1.5 bg-emerald-700 hover:bg-emerald-800 text-white text-xs font-medium rounded-lg transition-colors">
              Analyze
            </button>
          </form>
          <button
            onClick={handleExportCsv}
            className="inline-flex items-center gap-1.5 px-3 py-1.5 bg-white border border-gray-200 hover:bg-gray-50 text-gray-600 text-xs font-medium rounded-lg transition-colors"
          >
            <Download className="w-3.5 h-3.5 text-emerald-600" /> CSV
          </button>
        </div>
      </div>

      {/* Candidate disease table */}
      <div className="bg-white rounded-xl border border-gray-200/70 overflow-hidden">
        <div className="px-5 pt-5 pb-3">
          <h3 className="text-sm font-semibold text-gray-900">Candidate Disease Ranking</h3>
          <p className="text-xs text-gray-400 mt-0.5">Scored across Target, Pathway, Distance & Clinical evidence vectors</p>
        </div>
        <div className="overflow-x-auto">
          <table className="w-full text-left">
            <thead>
              <tr className="border-t border-b border-gray-100 text-[10px] uppercase tracking-widest text-gray-400 bg-gray-50/60">
                <th className="px-5 py-3 font-semibold">Rank</th>
                <th className="px-5 py-3 font-semibold">Disease</th>
                <th className="px-5 py-3 font-semibold">Ontology</th>
                <th className="px-5 py-3 font-semibold">Evidence</th>
                <th className="px-5 py-3 font-semibold">Confidence</th>
                <th className="px-5 py-3 font-semibold">Targets</th>
              </tr>
            </thead>
            <tbody className="divide-y divide-gray-50">
              {candidate_diseases.map((d) => (
                <tr key={d.name} className="hover:bg-gray-50/60 transition-colors text-sm">
                  <td className="px-5 py-3 font-semibold text-emerald-700 font-mono">#{d.rank}</td>
                  <td className="px-5 py-3 font-medium text-gray-900">{d.name}</td>
                  <td className="px-5 py-3 text-gray-400 font-mono text-xs">{d.ontology_id}</td>
                  <td className="px-5 py-3 font-semibold text-emerald-700 font-mono">{d.evidence_score}</td>
                  <td className="px-5 py-3">
                    <span className="px-2.5 py-0.5 rounded-full text-xs font-medium bg-emerald-50 text-emerald-800 border border-emerald-200">
                      {(d.confidence * 100).toFixed(0)}%
                    </span>
                  </td>
                  <td className="px-5 py-3">
                    <div className="flex flex-wrap gap-1">
                      {d.targets.map((t) => (
                        <span key={t} className="px-2 py-0.5 bg-gray-100 rounded text-[10px] font-mono text-gray-600 border border-gray-200">
                          {t}
                        </span>
                      ))}
                    </div>
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </div>

      {/* Summary */}
      {summary && (
        <section>
          <h3 className="text-sm font-semibold text-gray-900 mb-3">Scientific Evidence Summary</h3>
          <div className="bg-white rounded-xl border border-gray-200/70 p-5">
            <p className="text-sm text-gray-700 leading-relaxed">{summary}</p>
          </div>
        </section>
      )}
    </div>
  );
};

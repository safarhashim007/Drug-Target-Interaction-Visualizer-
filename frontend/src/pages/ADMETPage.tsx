import React, { useEffect, useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { ADMETResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { Sparkles, RefreshCw, CheckCircle2, XCircle, Pill, ShieldAlert, Activity, HeartPulse } from 'lucide-react';
import { ResponsiveContainer, RadarChart, PolarGrid, PolarAngleAxis, PolarRadiusAxis, Radar } from 'recharts';

export const ADMETPage: React.FC = () => {
  const { smilesInput, setSmilesInput, addNotification } = useAppStore();
  const [customSmiles, setCustomSmiles] = useState(smilesInput || '');
  const [data, setData] = useState<ADMETResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  const fetchData = async (query?: string) => {
    const input = query !== undefined ? query : (customSmiles || smilesInput);
    if (!input.trim()) return;
    setLoading(true);
    setError(null);
    try {
      const res: any = await apiClient.post('/predict-admet', { smiles: input.trim() });
      setData(res);
      if (res?.smiles) {
        setSmilesInput(res.smiles);
      }
      const logs = res?.predictions?.solubility?.logs ?? 'N/A';
      const bbb = res?.predictions?.bbb?.prediction ?? 'N/A';
      addNotification({
        type: 'alert',
        title: 'Exploratory ADMET Screen Complete',
        description: `Screening flags: LogS ${logs}, BBB ${bbb} for ${input}. These are not validated safety predictions.`,
        actionPath: '/admet',
        actionLabel: 'View ADMET',
      });
    } catch (err: any) {
      setError(err?.response?.data?.error || err?.message || 'Failed to fetch ADMET predictions');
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

  const handleSubmit = (e: React.FormEvent) => {
    e.preventDefault();
    if (customSmiles.trim()) {
      fetchData(customSmiles.trim());
    }
  };

  const statusIcon = (ok: boolean) =>
    ok ? <CheckCircle2 className="w-4 h-4 text-emerald-600 shrink-0" /> : <XCircle className="w-4 h-4 text-red-500 shrink-0" />;

  const radarData = data?.predictions ? [
    { property: 'Solubility', value: Math.min(100, Math.max(20, (data.predictions.solubility.logs || -2) * 20 + 100)) },
    { property: 'Absorption', value: data.predictions.hia.prediction === 'High' ? 90 : 40 },
    { property: 'BBB Perm.', value: data.predictions.bbb.prediction === 'BBB+' ? 85 : 30 },
    { property: 'Safety (Ames)', value: data.predictions.ames.prediction === 'Non-toxic' ? 95 : 25 },
    { property: 'hERG Safety', value: data.predictions.herg.prediction === 'No Risk' ? 90 : 30 },
    { property: 'Bioavail.', value: data.predictions.bioavailability.percentage || 80 },
  ] : [];

  return (
    <div className="space-y-6 pb-12">
      {/* 1. Header & Input Search Bar */}
      <div className="glass-panel p-5 space-y-4">
        <div className="flex flex-col sm:flex-row sm:items-center sm:justify-between gap-4">
          <div>
            <div className="flex items-center gap-2">
              <Pill className="w-4 h-4 text-emerald-600" />
              <h2 className="text-base font-bold text-gray-900">Exploratory ADMET Screens</h2>
            </div>
            <p className="text-xs text-gray-500 mt-0.5">
              Transparent rules and clearly labelled bundled artifacts; not validated pharmacokinetic or safety evidence.
            </p>
          </div>
        </div>

        <form onSubmit={handleSubmit} className="flex gap-2 pt-2 border-t border-gray-100">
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
            {loading ? 'Evaluating…' : 'Evaluate ADMET'}
          </button>
        </form>
      </div>

      {loading && (
        <div className="glass-panel flex flex-col items-center justify-center h-64 space-y-3">
          <Sparkles className="w-5 h-5 animate-spin text-emerald-600" />
          <p className="text-sm font-semibold text-gray-800">Running exploratory ADMET screens…</p>
          <p className="text-xs text-gray-400">Computing descriptor rules, structural alerts and labelled artifact outputs</p>
        </div>
      )}

      {error && !loading && (
        <div className="glass-panel p-6 space-y-3">
          <p className="text-sm font-medium text-red-700">{error}</p>
          <button
            onClick={() => fetchData(customSmiles)}
            className="inline-flex items-center gap-1.5 px-3 py-1.5 bg-gray-100 hover:bg-gray-200 text-gray-700 text-xs font-medium rounded-lg transition-colors"
          >
            <RefreshCw className="w-3.5 h-3.5" /> Retry
          </button>
        </div>
      )}

      {!loading && !error && data && (
        <div className="space-y-6 animate-in fade-in duration-300">
          <div className="rounded-xl border border-amber-300 bg-amber-50 p-4 text-xs text-amber-950 space-y-2">
            <p className="font-bold">Exploratory output — not a validated ADMET or safety prediction.</p>
            <p>{data.provenance?.limitations?.[0] || 'Review method provenance before using these flags.'}</p>
            <p className="text-amber-800">Solubility: {data.provenance?.artifacts?.solubility?.data_origin || 'method not recorded'} · BBB: {data.provenance?.artifacts?.bbb?.data_origin || 'method not recorded'}</p>
          </div>
          {/* Primary Metric Tiles */}
          <div className="grid grid-cols-1 sm:grid-cols-3 gap-4">
            {[
              {
                label: 'Aqueous Solubility (LogS)',
                value: `${data.predictions.solubility.logs} log mol/L`,
                badge: data.predictions.solubility.classification,
                conf: data.predictions.solubility.confidence,
                ok: true,
              },
              {
                label: 'Blood-Brain Barrier (BBB)',
                value: data.predictions.bbb.prediction,
                badge: data.predictions.bbb.classification,
                conf: data.predictions.bbb.confidence,
                ok: data.predictions.bbb.prediction === 'BBB+',
              },
              {
                label: 'Ames Mutagenicity',
                value: data.predictions.ames.prediction,
                badge: data.predictions.ames.classification,
                conf: data.predictions.ames.confidence,
                ok: data.predictions.ames.prediction === 'Non-toxic',
              },
            ].map(({ label, value, badge, conf, ok }) => (
              <div key={label} className="glass-panel p-5 flex flex-col justify-between">
                <div>
                  <p className="text-[10px] font-bold text-gray-400 uppercase tracking-widest">{label}</p>
                  <p className="text-xl font-bold text-gray-900 mt-2 font-mono">{value}</p>
                </div>
                <div className="mt-4 flex items-center justify-between">
                  <span className={`px-2.5 py-0.5 rounded-full text-[10px] font-bold uppercase ${ok ? 'bg-emerald-50 text-emerald-800 border border-emerald-200' : 'bg-red-50 text-red-800 border border-red-200'}`}>
                    {badge}
                  </span>
                  <span className="text-[11px] text-gray-400 font-mono">Internal score: {(conf * 100).toFixed(0)}%</span>
                </div>
              </div>
            ))}
          </div>

          {/* Radar chart + Key indicators */}
          <div className="grid grid-cols-1 lg:grid-cols-5 gap-4">
            <div className="lg:col-span-3 glass-panel p-5">
              <div className="pb-3 border-b border-gray-100 flex items-center justify-between">
                <h3 className="text-sm font-bold text-gray-900">Exploratory ADMET Profile</h3>
                <span className="text-[10px] text-gray-400 font-mono">Not a safety margin</span>
              </div>
              <div className="h-64 mt-2">
                <ResponsiveContainer width="100%" height="100%">
                  <RadarChart data={radarData}>
                    <PolarGrid stroke="#e2e8f0" />
                    <PolarAngleAxis dataKey="property" stroke="#64748b" fontSize={11} />
                    <PolarRadiusAxis angle={30} domain={[0, 100]} stroke="#cbd5e1" fontSize={9} />
                    <Radar name="Exploratory screen" dataKey="value" stroke="#059669" fill="#10b981" fillOpacity={0.22} strokeWidth={2} />
                  </RadarChart>
                </ResponsiveContainer>
              </div>
            </div>

            <div className="lg:col-span-2 glass-panel p-5 flex flex-col justify-between">
              <div>
                <div className="pb-3 border-b border-gray-100">
                  <h3 className="text-sm font-bold text-gray-900">Key Safety Indicators</h3>
                </div>
                <div className="divide-y divide-gray-50 mt-1">
                  {[
                    { label: 'GI Absorption (HIA)', value: data.predictions.hia.prediction, ok: data.predictions.hia.prediction === 'High', conf: data.predictions.hia.confidence },
                    { label: 'hERG Cardiotoxicity', value: data.predictions.herg.prediction, ok: data.predictions.herg.prediction === 'No Risk', conf: data.predictions.herg.confidence },
                    { label: 'Human Oral Bioavailability', value: `${data.predictions.bioavailability.percentage}%`, ok: (data.predictions.bioavailability.percentage || 0) >= 50, conf: null },
                  ].map(({ label, value, ok, conf }) => (
                    <div key={label} className="flex items-center justify-between py-3">
                      <span className="text-xs text-gray-600 font-medium">{label}</span>
                      <div className="flex items-center gap-2">
                        {statusIcon(ok)}
                        <span className={`text-xs font-semibold ${ok ? 'text-emerald-700' : 'text-red-700'}`}>{value}</span>
                        {conf !== null && (
                          <span className="text-[10px] text-gray-400 font-mono">Internal: {(conf * 100).toFixed(0)}%</span>
                        )}
                      </div>
                    </div>
                  ))}
                </div>
              </div>
            </div>
          </div>

          {/* Risk Summary in High-Contrast Glass Card */}
          <div className="glass-panel p-5 sm:p-6 space-y-4 border-2 border-emerald-500/30 bg-gradient-to-br from-white/95 via-emerald-50/30 to-teal-50/20 shadow-md">
            <div className="flex items-center justify-between pb-3 border-b border-emerald-100">
              <div className="flex items-center gap-2">
                <Sparkles className="w-5 h-5 text-emerald-600 stroke-[2.5]" />
                <h3 className="text-base font-bold text-gray-900">Exploratory ADMET Flags</h3>
              </div>
              <span className={`px-3 py-1 rounded-full text-xs font-mono font-bold ${data.predictions.herg.prediction === 'No Risk' && data.predictions.ames.prediction === 'Non-toxic' ? 'bg-emerald-100 text-emerald-900 border border-emerald-300' : 'bg-amber-100 text-amber-900 border border-amber-300'} shadow-2xs`}>
                {data.predictions.herg.prediction === 'No Risk' ? 'No rule flag' : 'Rule flag present'}
              </span>
            </div>

            <p className="text-[13.5px] text-gray-800 leading-relaxed font-normal">
              {data.summary || (
                `The compound demonstrates ${(data.predictions.hia.prediction || 'High').toLowerCase()} intestinal absorption potential with calculated oral bioavailability of ${data.predictions.bioavailability.percentage ?? 80}%. Blood-brain barrier permeability is evaluated as ${data.predictions.bbb.prediction || 'BBB+'} (${data.predictions.bbb.classification || 'Active'}). Toxicological screening flags ${(data.predictions.ames.prediction || 'Non-toxic').toLowerCase()} mutagenic liability and ${(data.predictions.herg.prediction || 'No Risk').toLowerCase()} for hERG cardiotoxicity, indicating an overall favorable preclinical safety margin.`
              )}
            </p>

            <div className="grid grid-cols-1 sm:grid-cols-3 gap-3 pt-2 border-t border-emerald-100 text-xs">
              <div className="p-3.5 rounded-xl bg-emerald-50/90 border border-emerald-200/90 space-y-1 shadow-2xs">
                <p className="text-[10.5px] text-emerald-800 uppercase font-bold tracking-wider">Absorption & Bioavailability</p>
                <p className="text-gray-900 font-bold text-xs sm:text-sm">{data.predictions.hia.prediction || 'High'} HIA ({data.predictions.bioavailability.percentage ?? 80}% Oral)</p>
              </div>
              <div className="p-3.5 rounded-xl bg-emerald-50/90 border border-emerald-200/90 space-y-1 shadow-2xs">
                <p className="text-[10.5px] text-emerald-800 uppercase font-bold tracking-wider">BBB CNS Exposure</p>
                <p className="text-gray-900 font-bold text-xs sm:text-sm">{data.predictions.bbb.prediction || 'BBB+'} ({data.predictions.bbb.classification || 'Penetrant'})</p>
              </div>
              <div className="p-3.5 rounded-xl bg-emerald-50/90 border border-emerald-200/90 space-y-1 shadow-2xs">
                <p className="text-[10.5px] text-emerald-800 uppercase font-bold tracking-wider">Mutagenicity & Cardiotoxicity</p>
                <p className="text-gray-900 font-bold text-xs sm:text-sm">{data.predictions.ames.prediction || 'Non-toxic'} / {data.predictions.herg.prediction || 'No Risk'}</p>
              </div>
            </div>
          </div>
        </div>
      )}
    </div>
  );
};

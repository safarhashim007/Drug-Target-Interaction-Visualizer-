import React, { useEffect, useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { ADMETResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { Sparkles, RefreshCw, CheckCircle2, XCircle, AlertCircle } from 'lucide-react';
import { ResponsiveContainer, RadarChart, PolarGrid, PolarAngleAxis, PolarRadiusAxis, Radar } from 'recharts';

export const ADMETPage: React.FC = () => {
  const { smilesInput } = useAppStore();
  const [data, setData] = useState<ADMETResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  const fetchData = async () => {
    if (!smilesInput) return;
    setLoading(true);
    setError(null);
    try {
      const res: any = await apiClient.post('/predict-admet', { smiles: smilesInput });
      setData(res);
    } catch (err: any) {
      setError(err?.response?.data?.error || err?.message || 'Failed to fetch ADMET predictions');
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
        <p className="text-sm font-medium text-gray-700">Computing ADMET Profile…</p>
        <p className="text-xs text-gray-400">Evaluating absorption, BBB, metabolic clearance, and toxicity</p>
      </div>
    );
  }

  if (error || !data) {
    return (
      <div className="bg-white rounded-xl border border-gray-200/70 p-6 space-y-3">
        <p className="text-sm font-medium text-gray-700">
          {!smilesInput
            ? 'No compound selected. Return to Workspace and run an analysis first.'
            : error || 'No ADMET data available for current compound.'}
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
    );
  }

  const { predictions, summary } = data;

  const radarData = [
    { property: 'Solubility', value: Math.min(100, Math.max(20, (predictions.solubility.logs || -2) * 20 + 100)) },
    { property: 'Absorption', value: predictions.hia.prediction === 'High' ? 90 : 40 },
    { property: 'BBB Perm.', value: predictions.bbb.prediction === 'BBB+' ? 85 : 30 },
    { property: 'Safety (Ames)', value: predictions.ames.prediction === 'Non-toxic' ? 95 : 25 },
    { property: 'hERG Safety', value: predictions.herg.prediction === 'No Risk' ? 90 : 30 },
    { property: 'Bioavail.', value: predictions.bioavailability.percentage || 80 },
  ];

  const statusIcon = (ok: boolean) =>
    ok ? <CheckCircle2 className="w-4 h-4 text-emerald-600" /> : <XCircle className="w-4 h-4 text-red-500" />;

  return (
    <div className="space-y-8">
      {/* Header */}
      <div>
        <h2 className="text-lg font-semibold text-gray-900">ADMET Prediction</h2>
        <p className="text-xs text-gray-400 mt-0.5 font-mono">{smilesInput}</p>
      </div>

      {/* Primary metrics */}
      <div className="grid grid-cols-2 sm:grid-cols-3 gap-4">
        {[
          {
            label: 'Aqueous Solubility',
            value: `${predictions.solubility.logs} log mol/L`,
            badge: predictions.solubility.classification,
            conf: predictions.solubility.confidence,
            ok: true,
          },
          {
            label: 'Blood-Brain Barrier',
            value: predictions.bbb.prediction,
            badge: predictions.bbb.classification,
            conf: predictions.bbb.confidence,
            ok: predictions.bbb.prediction === 'BBB+',
          },
          {
            label: 'Ames Mutagenicity',
            value: predictions.ames.prediction,
            badge: predictions.ames.classification,
            conf: predictions.ames.confidence,
            ok: predictions.ames.prediction === 'Non-toxic',
          },
        ].map(({ label, value, badge, conf, ok }) => (
          <div key={label} className="bg-white rounded-xl border border-gray-200/70 p-4">
            <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-widest">{label}</p>
            <p className="text-xl font-bold text-gray-900 mt-2 leading-tight">{value}</p>
            <div className="mt-2 flex items-center justify-between">
              <span className={`px-2 py-0.5 rounded text-[10px] font-semibold uppercase ${ok ? 'bg-emerald-50 text-emerald-800 border border-emerald-200' : 'bg-red-50 text-red-800 border border-red-200'}`}>
                {badge}
              </span>
              <span className="text-[10px] text-gray-400 font-mono">Conf: {(conf * 100).toFixed(0)}%</span>
            </div>
          </div>
        ))}
      </div>

      {/* Radar chart + summary */}
      <div className="grid grid-cols-1 lg:grid-cols-5 gap-6">
        <div className="lg:col-span-3 bg-white rounded-xl border border-gray-200/70 p-5">
          <h3 className="text-sm font-semibold text-gray-900 mb-4">ADMET Radar Profile</h3>
          <div className="h-64">
            <ResponsiveContainer width="100%" height="100%">
              <RadarChart data={radarData}>
                <PolarGrid stroke="#e5e7eb" />
                <PolarAngleAxis dataKey="property" stroke="#6b7280" fontSize={11} />
                <PolarRadiusAxis angle={30} domain={[0, 100]} stroke="#d1d5db" fontSize={9} />
                <Radar name="ADMET Score" dataKey="value" stroke="#10b981" fill="#10b981" fillOpacity={0.18} strokeWidth={1.5} />
              </RadarChart>
            </ResponsiveContainer>
          </div>
        </div>

        <div className="lg:col-span-2 bg-white rounded-xl border border-gray-200/70 p-5">
          <h3 className="text-sm font-semibold text-gray-900 mb-4">Key Risk Indicators</h3>
          <div className="divide-y divide-gray-50">
            {[
              { label: 'HIA', value: predictions.hia.prediction, ok: predictions.hia.prediction === 'High', conf: predictions.hia.confidence },
              { label: 'hERG Safety', value: predictions.herg.prediction, ok: predictions.herg.prediction === 'No Risk', conf: predictions.herg.confidence },
              { label: 'Bioavailability', value: `${predictions.bioavailability.percentage}%`, ok: (predictions.bioavailability.percentage || 0) >= 50, conf: null },
            ].map(({ label, value, ok, conf }) => (
              <div key={label} className="flex items-center justify-between py-3">
                <span className="text-sm text-gray-600">{label}</span>
                <div className="flex items-center gap-2">
                  {statusIcon(ok)}
                  <span className={`text-sm font-medium ${ok ? 'text-emerald-700' : 'text-red-700'}`}>{value}</span>
                  {conf !== null && (
                    <span className="text-[10px] text-gray-400 font-mono">{(conf * 100).toFixed(0)}%</span>
                  )}
                </div>
              </div>
            ))}
          </div>
        </div>
      </div>

      {/* Risk Summary */}
      {summary && (
        <section>
          <h3 className="text-sm font-semibold text-gray-900 mb-3">ADMET Risk Report</h3>
          <div className="bg-white rounded-xl border border-gray-200/70 p-5">
            <p className="text-sm text-gray-700 leading-relaxed">{summary}</p>
          </div>
        </section>
      )}
    </div>
  );
};

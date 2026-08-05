import React, { useEffect, useState } from 'react';
import { Card } from '@/components/ui/Card';
import { useAppStore } from '@/store/useAppStore';
import { ADMETResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { Pill, AlertCircle, CheckCircle2, ShieldAlert, Activity, Sparkles } from 'lucide-react';
import { ResponsiveContainer, RadarChart, PolarGrid, PolarAngleAxis, PolarRadiusAxis, Radar } from 'recharts';

export const ADMETPage: React.FC = () => {
  const { smilesInput } = useAppStore();
  const [data, setData] = useState<ADMETResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  useEffect(() => {
    const fetchData = async () => {
      setLoading(true);
      setError(null);
      try {
        const res: any = await apiClient.post('/predict-admet', { smiles: smilesInput });
        setData(res);
      } catch (err: any) {
        setError(err.message || 'Failed to fetch ADMET predictions');
      } finally {
        setLoading(false);
      }
    };
    fetchData();
  }, [smilesInput]);

  if (loading) {
    return (
      <div className="flex items-center justify-center h-64 text-gray-400 font-mono text-xs">
        <Sparkles className="w-5 h-5 animate-spin mr-2 text-blue-400" /> Computing ADMET Pharmacokinetic Profile...
      </div>
    );
  }

  if (error || !data) {
    return (
      <Card title="ADMET Property Prediction">
        <p className="text-xs text-red-400 font-mono">{error || 'No ADMET data available for current compound.'}</p>
      </Card>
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

  return (
    <div className="space-y-6">
      <div>
        <h2 className="text-xl font-bold text-white tracking-tight">ADMET Pharmacokinetics & Toxicity Profile</h2>
        <p className="text-xs text-gray-400 mt-1 font-mono">Input SMILES: {smilesInput}</p>
      </div>

      <div className="grid grid-cols-1 md:grid-cols-2 lg:grid-cols-3 gap-4">
        {/* Solubility Card */}
        <div className="bg-[#111827] border border-[#1f293d] p-4 rounded-xl">
          <p className="text-[10px] uppercase tracking-wider text-gray-400 font-semibold">Aqueous Solubility (ESOL)</p>
          <p className="text-xl font-bold text-white mt-1">{predictions.solubility.logs} log mol/L</p>
          <div className="mt-2 flex items-center justify-between text-xs">
            <span className="px-2 py-0.5 rounded text-[10px] bg-emerald-500/10 text-emerald-400 border border-emerald-500/30">
              {predictions.solubility.classification}
            </span>
            <span className="text-gray-500 font-mono text-[10px]">Conf: {(predictions.solubility.confidence * 100).toFixed(0)}%</span>
          </div>
        </div>

        {/* BBB Card */}
        <div className="bg-[#111827] border border-[#1f293d] p-4 rounded-xl">
          <p className="text-[10px] uppercase tracking-wider text-gray-400 font-semibold">BBB Permeability</p>
          <p className="text-xl font-bold text-white mt-1">{predictions.bbb.prediction}</p>
          <div className="mt-2 flex items-center justify-between text-xs">
            <span className="px-2 py-0.5 rounded text-[10px] bg-blue-500/10 text-blue-400 border border-blue-500/30">
              {predictions.bbb.classification}
            </span>
            <span className="text-gray-500 font-mono text-[10px]">Conf: {(predictions.bbb.confidence * 100).toFixed(0)}%</span>
          </div>
        </div>

        {/* Ames Toxicity Card */}
        <div className="bg-[#111827] border border-[#1f293d] p-4 rounded-xl">
          <p className="text-[10px] uppercase tracking-wider text-gray-400 font-semibold">Ames Mutagenicity Alert</p>
          <p className="text-xl font-bold text-white mt-1">{predictions.ames.prediction}</p>
          <div className="mt-2 flex items-center justify-between text-xs">
            <span className={`px-2 py-0.5 rounded text-[10px] border ${
              predictions.ames.prediction === 'Non-toxic' 
                ? 'bg-emerald-500/10 text-emerald-400 border-emerald-500/30' 
                : 'bg-red-500/10 text-red-400 border-red-500/30'
            }`}>
              {predictions.ames.classification}
            </span>
            <span className="text-gray-500 font-mono text-[10px]">Conf: {(predictions.ames.confidence * 100).toFixed(0)}%</span>
          </div>
        </div>
      </div>

      <div className="grid grid-cols-1 lg:grid-cols-3 gap-6">
        <Card className="lg:col-span-2" title="ADMET Profile Radar Chart" subtitle="Multi-parameter pharmacokinetic scoring">
          <div className="h-72">
            <ResponsiveContainer width="100%" height="100%">
              <RadarChart data={radarData}>
                <PolarGrid stroke="#1f293d" />
                <PolarAngleAxis dataKey="property" stroke="#9ca3af" fontSize={11} />
                <PolarRadiusAxis angle={30} domain={[0, 100]} stroke="#4b5563" fontSize={9} />
                <Radar name="ADMET Score" dataKey="value" stroke="#3b82f6" fill="#3b82f6" fillOpacity={0.3} />
              </RadarChart>
            </ResponsiveContainer>
          </div>
        </Card>

        <Card title="Scientific ADMET Risk Report" subtitle="Deterministic risk breakdown">
          <div className="p-4 bg-[#090d16] border border-[#1f293d] rounded-xl text-xs text-gray-300 leading-relaxed font-sans">
            {summary}
          </div>
        </Card>
      </div>
    </div>
  );
};

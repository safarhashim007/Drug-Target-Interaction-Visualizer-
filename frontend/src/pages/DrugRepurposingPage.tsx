import React, { useEffect, useState } from 'react';
import { Card } from '@/components/ui/Card';
import { RepurposingResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { Share2, Sparkles, CheckCircle2 } from 'lucide-react';

export const DrugRepurposingPage: React.FC = () => {
  const [data, setData] = useState<RepurposingResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  useEffect(() => {
    const fetchData = async () => {
      setLoading(true);
      setError(null);
      try {
        const res: any = await apiClient.post('/repurpose-drug', {
          drug_input: 'Aspirin',
          top_n: 5,
        });
        setData(res);
      } catch (err: any) {
        setError(err.message || 'Failed to analyze drug repurposing');
      } finally {
        setLoading(false);
      }
    };
    fetchData();
  }, []);

  if (loading) {
    return (
      <div className="flex items-center justify-center h-64 text-gray-400 font-mono text-xs">
        <Sparkles className="w-5 h-5 animate-spin mr-2 text-purple-400" /> Computing Multi-Vector Disease Ranking Ensemble...
      </div>
    );
  }

  if (error || !data) {
    return (
      <Card title="AI-Assisted Drug Repurposing">
        <p className="text-xs text-red-400 font-mono">{error || 'No repurposing candidate rankings available.'}</p>
      </Card>
    );
  }

  const { drug, candidate_diseases, summary } = data;

  return (
    <div className="space-y-6">
      <div>
        <h2 className="text-xl font-bold text-white tracking-tight">AI-Assisted Drug Repurposing Engine</h2>
        <p className="text-xs text-gray-400 mt-1 font-mono">
          Query Drug: {drug.name} ({drug.mechanism})
        </p>
      </div>

      <Card title="Repurposing Candidate Disease Ranking" subtitle="Scored across Target, Pathway, Distance & Clinical evidence vectors">
        <div className="overflow-x-auto">
          <table className="w-full text-left border-collapse">
            <thead>
              <tr className="border-b border-[#1f293d] text-[10px] uppercase text-gray-400 font-mono">
                <th className="p-3">Rank</th>
                <th className="p-3">Candidate Disease</th>
                <th className="p-3">Ontology ID</th>
                <th className="p-3">Evidence Score</th>
                <th className="p-3">Confidence</th>
                <th className="p-3">Targets Involved</th>
              </tr>
            </thead>
            <tbody className="divide-y divide-[#1f293d] text-xs font-mono">
              {candidate_diseases.map((d) => (
                <tr key={d.name} className="hover:bg-[#151d30] transition-colors">
                  <td className="p-3 font-bold text-purple-400">#{d.rank}</td>
                  <td className="p-3 text-white font-bold">{d.name}</td>
                  <td className="p-3 text-gray-400">{d.ontology_id}</td>
                  <td className="p-3 font-bold text-emerald-400">{d.evidence_score}</td>
                  <td className="p-3 text-gray-300">{(d.confidence * 100).toFixed(0)}%</td>
                  <td className="p-3 text-gray-400">{d.targets.join(', ')}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </Card>

      <Card title="Scientific Evidence Summary" subtitle="Deterministic evidence synthesis">
        <p className="text-xs text-gray-300 leading-relaxed font-sans bg-[#090d16] p-4 rounded-xl border border-[#1f293d]">
          {summary}
        </p>
      </Card>
    </div>
  );
};

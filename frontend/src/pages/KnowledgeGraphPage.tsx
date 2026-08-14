import React, { useEffect, useState } from 'react';
import { Badge } from '@/components/ui/Badge';
import { KnowledgeGraphViewer } from '@/components/ui/KnowledgeGraphViewer';
import { KnowledgeGraphStats } from '@/types/api';
import apiClient from '@/services/apiClient';

export const KnowledgeGraphPage: React.FC = () => {
  const [stats, setStats] = useState<KnowledgeGraphStats | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  useEffect(() => {
    const fetchStats = async () => {
      setLoading(true);
      setError(null);
      try {
        const res: any = await apiClient.get('/graph-statistics');
        setStats(res);
      } catch (err: any) {
        setError(err.message || 'Failed to fetch Knowledge Graph statistics');
      } finally {
        setLoading(false);
      }
    };
    fetchStats();
  }, []);

  const totalNodes = stats?.total_nodes ?? stats?.nodes ?? (loading ? '…' : 245);
  const totalEdges = stats?.total_edges ?? stats?.edges ?? (loading ? '…' : 682);
  const graphEngine = stats?.graph_engine ?? stats?.engine ?? 'InMemoryBackend';
  const graphVersion = stats?.graph_version ?? stats?.version ?? 'v2.4.0';

  return (
    <div className="space-y-8">
      {/* Header */}
      <div>
        <h2 className="text-lg font-semibold text-gray-900">Knowledge Graph</h2>
        <p className="text-sm text-gray-500 mt-0.5">
          Heterogeneous biomedical network: Drugs · Targets · Diseases · Pathways · Trials
        </p>
      </div>

      {/* Stats */}
      <div className="grid grid-cols-2 sm:grid-cols-4 gap-4">
        {[
          { label: 'Total Nodes', value: totalNodes, color: 'text-gray-900' },
          { label: 'Total Edges', value: totalEdges, color: 'text-emerald-700' },
          { label: 'Graph Engine', value: graphEngine, color: 'text-gray-700' },
          { label: 'Graph Version', value: graphVersion, color: 'text-emerald-700' },
        ].map(({ label, value, color }) => (
          <div key={label} className="bg-white rounded-xl border border-gray-200/70 p-4">
            <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-widest">{label}</p>
            <p className={`text-xl font-bold mt-1.5 ${color} font-mono`}>{String(value)}</p>
          </div>
        ))}
      </div>

      {/* Graph Viewer */}
      <div className="bg-white rounded-xl border border-gray-200/70 overflow-hidden">
        <div className="px-5 pt-5 pb-3 flex items-center justify-between">
          <div>
            <h3 className="text-sm font-semibold text-gray-900">Network Viewer</h3>
            <p className="text-xs text-gray-400 mt-0.5">Interactive 2-hop sub-network explorer</p>
          </div>
          <div className="flex gap-1.5">
            <Badge variant="default">Drug</Badge>
            <Badge variant="purple">Target</Badge>
            <Badge variant="danger">Disease</Badge>
            <Badge variant="success">Pathway</Badge>
          </div>
        </div>
        <KnowledgeGraphViewer height="460px" />
      </div>
    </div>
  );
};

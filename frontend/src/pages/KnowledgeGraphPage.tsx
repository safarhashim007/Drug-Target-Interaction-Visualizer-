import React, { useEffect, useState } from 'react';
import { Card } from '@/components/ui/Card';
import { Badge } from '@/components/ui/Badge';
import { KnowledgeGraphViewer } from '@/components/ui/KnowledgeGraphViewer';
import { KnowledgeGraphStats } from '@/types/api';
import apiClient from '@/services/apiClient';
import { Network, Sparkles, Database, Layers, Search } from 'lucide-react';

export const KnowledgeGraphPage: React.FC = () => {
  const [stats, setStats] = useState<KnowledgeGraphStats | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [searchNode, setSearchNode] = useState('Aspirin');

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

  return (
    <div className="space-y-6">
      <div>
        <h2 className="text-xl font-bold text-white tracking-tight">Biomedical Knowledge Graph Explorer</h2>
        <p className="text-xs text-gray-400 mt-1">
          Heterogeneous network linking Drugs, Targets, Diseases, Pathways, Trials & Publications.
        </p>
      </div>

      {stats && (
        <div className="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-4 gap-4">
          <div className="p-4 bg-[#111827] border border-[#1f293d] rounded-xl">
            <p className="text-[10px] uppercase text-gray-400 font-semibold">Total Nodes</p>
            <p className="text-2xl font-bold text-white mt-1">{stats.total_nodes}</p>
          </div>
          <div className="p-4 bg-[#111827] border border-[#1f293d] rounded-xl">
            <p className="text-[10px] uppercase text-gray-400 font-semibold">Total Edges</p>
            <p className="text-2xl font-bold text-purple-400 mt-1">{stats.total_edges}</p>
          </div>
          <div className="p-4 bg-[#111827] border border-[#1f293d] rounded-xl">
            <p className="text-[10px] uppercase text-gray-400 font-semibold">Graph Engine</p>
            <p className="text-2xl font-bold text-blue-400 mt-1">InMemoryBackend</p>
          </div>
          <div className="p-4 bg-[#111827] border border-[#1f293d] rounded-xl">
            <p className="text-[10px] uppercase text-gray-400 font-semibold">Graph Version</p>
            <p className="text-2xl font-bold text-emerald-400 mt-1">{stats.graph_version}</p>
          </div>
        </div>
      )}

      <Card
        title="Cytoscape.js Network Viewer"
        subtitle="Interactive 2-hop sub-network explorer"
        action={
          <div className="flex gap-2">
            <Badge variant="default">Drug</Badge>
            <Badge variant="purple">Target</Badge>
            <Badge variant="danger">Disease</Badge>
            <Badge variant="success">Pathway</Badge>
          </div>
        }
      >
        <KnowledgeGraphViewer height="420px" />
      </Card>
    </div>
  );
};

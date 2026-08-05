import React from 'react';
import { Card } from '@/components/ui/Card';
import { MetricCard } from '@/components/ui/MetricCard';
import { useAppStore } from '@/store/useAppStore';
import {
  BrainCircuit,
  Pill,
  Target,
  Filter,
  Network,
  Activity,
  ArrowUpRight,
  Database,
  Sparkles,
} from 'lucide-react';
import {
  ResponsiveContainer,
  AreaChart,
  Area,
  XAxis,
  YAxis,
  Tooltip,
  BarChart,
  Bar,
} from 'recharts';

const mockPerformanceData = [
  { name: '00:00', requests: 120, latency: 18 },
  { name: '04:00', requests: 80, latency: 15 },
  { name: '08:00', requests: 450, latency: 22 },
  { name: '12:00', requests: 980, latency: 28 },
  { name: '16:00', requests: 820, latency: 24 },
  { name: '20:00', requests: 310, latency: 19 },
];

const mockCategoryData = [
  { category: 'Descriptors', count: 1240 },
  { category: 'ADMET', count: 890 },
  { category: 'Affinity', count: 650 },
  { category: 'Screening', count: 420 },
  { category: 'Docking', count: 310 },
  { category: 'Repurposing', count: 190 },
];

export const DashboardPage: React.FC = () => {
  const { smilesInput, targetInput } = useAppStore();

  return (
    <div className="space-y-6">
      <div>
        <h2 className="text-xl font-bold text-white tracking-tight">AI Computational Discovery Dashboard</h2>
        <p className="text-xs text-gray-400 mt-1">
          Active Compound: <span className="font-mono text-blue-400">{smilesInput}</span> | Target:{' '}
          <span className="font-mono text-indigo-400">{targetInput}</span>
        </p>
      </div>

      <div className="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-4 gap-4">
        <MetricCard
          label="Total Analyses"
          value="3,700+"
          subtext="v3.7 platform execution"
          icon={<BrainCircuit className="w-5 h-5" />}
          color="text-blue-400"
        />
        <MetricCard
          label="Target Panel"
          value="50 Targets"
          subtext="Curated human proteins"
          icon={<Target className="w-5 h-5" />}
          color="text-indigo-400"
        />
        <MetricCard
          label="Knowledge Graph"
          value="384 Nodes"
          subtext="1,247 biomedical edges"
          icon={<Network className="w-5 h-5" />}
          color="text-purple-400"
        />
        <MetricCard
          label="API Latency"
          value="18 ms"
          subtext="Hybrid Cache Hit Ratio: 89%"
          icon={<Activity className="w-5 h-5" />}
          color="text-emerald-400"
        />
      </div>

      <div className="grid grid-cols-1 lg:grid-cols-3 gap-6">
        <Card className="lg:col-span-2" title="API Execution Volume & Latency" subtitle="Real-time throughput metrics">
          <div className="h-64 mt-2">
            <ResponsiveContainer width="100%" height="100%">
              <AreaChart data={mockPerformanceData}>
                <defs>
                  <linearGradient id="colorReq" x1="0" y1="0" x2="0" y2="1">
                    <stop offset="5%" stopColor="#3b82f6" stopOpacity={0.4} />
                    <stop offset="95%" stopColor="#3b82f6" stopOpacity={0} />
                  </linearGradient>
                </defs>
                <XAxis dataKey="name" stroke="#4b5563" fontSize={11} />
                <YAxis stroke="#4b5563" fontSize={11} />
                <Tooltip
                  contentStyle={{ backgroundColor: '#111827', borderColor: '#1f293d', borderRadius: '8px' }}
                />
                <Area type="monotone" dataKey="requests" stroke="#3b82f6" fillOpacity={1} fill="url(#colorReq)" />
              </AreaChart>
            </ResponsiveContainer>
          </div>
        </Card>

        <Card title="Analysis Categorization" subtitle="Execution breakdown by endpoint">
          <div className="h-64 mt-2">
            <ResponsiveContainer width="100%" height="100%">
              <BarChart data={mockCategoryData} layout="vertical">
                <XAxis type="number" stroke="#4b5563" fontSize={11} />
                <YAxis dataKey="category" type="category" stroke="#4b5563" fontSize={11} width={80} />
                <Tooltip
                  contentStyle={{ backgroundColor: '#111827', borderColor: '#1f293d', borderRadius: '8px' }}
                />
                <Bar dataKey="count" fill="#8b5cf6" radius={[0, 4, 4, 0]} />
              </BarChart>
            </ResponsiveContainer>
          </div>
        </Card>
      </div>
    </div>
  );
};

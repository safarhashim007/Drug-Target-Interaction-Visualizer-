import React from 'react';
import { HeroSearchWorkflow } from '@/components/ui/HeroSearchWorkflow';
import { MetricCard } from '@/components/ui/MetricCard';
import { ChartContainer } from '@/components/ui/ChartContainer';
import {
  BrainCircuit,
  Target,
  Network,
  Activity,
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
  return (
    <div className="space-y-6">
      {/* Hero Workflow Area (Highest Visual Hierarchy) */}
      <HeroSearchWorkflow />

      {/* Quieter KPI Cards */}
      <div className="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-4 gap-4">
        <MetricCard
          label="Total Analyses"
          value="3,700+"
          subtext="v4.0 platform execution"
          icon={<BrainCircuit className="w-4 h-4" />}
        />
        <MetricCard
          label="Target Panel"
          value="50 Targets"
          subtext="Curated human proteins"
          icon={<Target className="w-4 h-4" />}
        />
        <MetricCard
          label="Knowledge Graph"
          value="384 Nodes"
          subtext="1,247 biomedical edges"
          icon={<Network className="w-4 h-4" />}
        />
        <MetricCard
          label="API Latency"
          value="18 ms"
          subtext="Hybrid Cache Hit Ratio: 89%"
          icon={<Activity className="w-4 h-4" />}
        />
      </div>

      {/* Accessible Refined Charts */}
      <div className="grid grid-cols-1 lg:grid-cols-3 gap-6">
        <div className="lg:col-span-2">
          <ChartContainer
            title="API Execution Volume & Latency"
            explanation="Tracks 24-hour API request volume and mean inference response latency across backend clusters."
            keyMetricLabel="Peak Throughput"
            keyMetricValue="980 req/min"
            updatedTimestamp="12 seconds ago"
            tableData={mockPerformanceData.map((d) => ({
              label: d.name,
              value: `${d.requests} reqs (${d.latency}ms)`,
              category: '24h Log',
            }))}
          >
            <div className="h-64 mt-2">
              <ResponsiveContainer width="100%" height="100%">
                <AreaChart data={mockPerformanceData}>
                  <defs>
                    <linearGradient id="colorReq" x1="0" y1="0" x2="0" y2="1">
                      <stop offset="5%" stopColor="#3b82f6" stopOpacity={0.3} />
                      <stop offset="95%" stopColor="#3b82f6" stopOpacity={0} />
                    </linearGradient>
                  </defs>
                  <XAxis dataKey="name" stroke="#6b7280" fontSize={11} />
                  <YAxis stroke="#6b7280" fontSize={11} />
                  <Tooltip
                    contentStyle={{
                      backgroundColor: '#0f1422',
                      borderColor: 'rgba(255,255,255,0.1)',
                      borderRadius: '12px',
                    }}
                  />
                  <Area
                    type="monotone"
                    dataKey="requests"
                    stroke="#3b82f6"
                    strokeWidth={2}
                    fillOpacity={1}
                    fill="url(#colorReq)"
                  />
                </AreaChart>
              </ResponsiveContainer>
            </div>
          </ChartContainer>
        </div>

        <div>
          <ChartContainer
            title="Analysis Categorization"
            explanation="Distribution of computational discovery queries executed by analytical module."
            keyMetricLabel="Top Category"
            keyMetricValue="Descriptors (1,240)"
            updatedTimestamp="1 minute ago"
            tableData={mockCategoryData.map((c) => ({
              label: c.category,
              value: c.count,
              category: 'Endpoint Category',
            }))}
          >
            <div className="h-64 mt-2">
              <ResponsiveContainer width="100%" height="100%">
                <BarChart data={mockCategoryData} layout="vertical">
                  <XAxis type="number" stroke="#6b7280" fontSize={11} />
                  <YAxis dataKey="category" type="category" stroke="#6b7280" fontSize={11} width={80} />
                  <Tooltip
                    contentStyle={{
                      backgroundColor: '#0f1422',
                      borderColor: 'rgba(255,255,255,0.1)',
                      borderRadius: '12px',
                    }}
                  />
                  <Bar dataKey="count" fill="#6366f1" radius={[0, 4, 4, 0]} />
                </BarChart>
              </ResponsiveContainer>
            </div>
          </ChartContainer>
        </div>
      </div>
    </div>
  );
};

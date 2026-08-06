import React, { useState } from 'react';
import { HeroSearchWorkflow } from '@/components/ui/HeroSearchWorkflow';
import { ChartContainer } from '@/components/ui/ChartContainer';
import { useAppStore } from '@/store/useAppStore';
import { useNavigate } from 'react-router-dom';
import {
  ChevronDown,
  ChevronRight,
  Clock,
  FlaskConical,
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

const QUICK_START_COMPOUNDS = [
  { name: 'Aspirin', smiles: 'CC(=O)OC1=CC=CC=C1C(=O)O', formula: 'C₉H₈O₄' },
  { name: 'Ibuprofen', smiles: 'CC(C)CC1=CC=C(C=C1)C(C)C(=O)O', formula: 'C₁₃H₁₈O₂' },
  { name: 'Caffeine', smiles: 'CN1C=NC2=C1C(=O)N(C(=O)N2C)C', formula: 'C₈H₁₀N₄O₂' },
  { name: 'Metformin', smiles: 'CN(C)C(=N)NC(=N)N', formula: 'C₄H₁₁N₅' },
];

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
  const { recentSearches, setSmilesInput } = useAppStore();
  const navigate = useNavigate();
  const [showInsights, setShowInsights] = useState(false);

  const handleQuickStart = (smiles: string) => {
    setSmilesInput(smiles);
    navigate('/compound-search');
  };

  const handleRecentClick = (query: string) => {
    setSmilesInput(query);
    navigate('/compound-search');
  };

  return (
    <div className="space-y-5">
      {/* Primary: Molecular Analysis Workspace */}
      <HeroSearchWorkflow />

      {/* Quick Start Compounds */}
      <div className="space-y-2">
        <h3 className="text-[11px] font-medium text-gray-500 uppercase tracking-wider px-0.5">
          Quick Start — Example Compounds
        </h3>
        <div className="grid grid-cols-2 lg:grid-cols-4 gap-2.5">
          {QUICK_START_COMPOUNDS.map((compound) => (
            <button
              key={compound.name}
              onClick={() => handleQuickStart(compound.smiles)}
              className="bg-[#111827] border border-white/[0.06] rounded-xl p-3.5 text-left hover:bg-white/[0.03] hover:border-white/[0.1] transition-all group"
            >
              <p className="text-xs font-semibold text-gray-200 group-hover:text-white transition-colors">
                {compound.name}
              </p>
              <p className="text-[10px] text-gray-500 font-mono mt-0.5">{compound.formula}</p>
              <p className="text-[10px] text-gray-600 font-mono mt-1 truncate">{compound.smiles}</p>
            </button>
          ))}
        </div>
      </div>

      {/* Recent Analyses */}
      {recentSearches.length > 0 && (
        <div className="space-y-2">
          <h3 className="text-[11px] font-medium text-gray-500 uppercase tracking-wider px-0.5 flex items-center gap-1.5">
            <Clock className="w-3 h-3" />
            Recent Analyses
          </h3>
          <div className="flex flex-wrap gap-1.5">
            {recentSearches.slice(0, 6).map((query, idx) => (
              <button
                key={`${query}-${idx}`}
                onClick={() => handleRecentClick(query)}
                className="px-2.5 py-1 rounded-lg text-[11px] font-mono text-gray-400 bg-white/[0.03] border border-white/[0.04] hover:bg-white/[0.06] hover:text-gray-300 transition-colors"
              >
                {query}
              </button>
            ))}
          </div>
        </div>
      )}

      {/* System Insights — Collapsible Secondary Section */}
      <div className="border-t border-white/[0.04] pt-4">
        <button
          onClick={() => setShowInsights(!showInsights)}
          className="flex items-center gap-1.5 text-[11px] font-medium text-gray-500 uppercase tracking-wider hover:text-gray-400 transition-colors"
        >
          {showInsights ? (
            <ChevronDown className="w-3 h-3" />
          ) : (
            <ChevronRight className="w-3 h-3" />
          )}
          System Insights
        </button>

        {showInsights && (
          <div className="grid grid-cols-1 lg:grid-cols-3 gap-4 mt-3 animate-in fade-in duration-200">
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
                <div className="h-52 mt-2">
                  <ResponsiveContainer width="100%" height="100%">
                    <AreaChart data={mockPerformanceData}>
                      <defs>
                        <linearGradient id="colorReq" x1="0" y1="0" x2="0" y2="1">
                          <stop offset="5%" stopColor="#3b82f6" stopOpacity={0.2} />
                          <stop offset="95%" stopColor="#3b82f6" stopOpacity={0} />
                        </linearGradient>
                      </defs>
                      <XAxis dataKey="name" stroke="#4b5563" fontSize={10} />
                      <YAxis stroke="#4b5563" fontSize={10} />
                      <Tooltip
                        contentStyle={{
                          backgroundColor: '#111827',
                          borderColor: 'rgba(255,255,255,0.06)',
                          borderRadius: '8px',
                          fontSize: '11px',
                        }}
                      />
                      <Area
                        type="monotone"
                        dataKey="requests"
                        stroke="#3b82f6"
                        strokeWidth={1.5}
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
                title="Analysis Distribution"
                explanation="Distribution of queries by analytical module."
                keyMetricLabel="Top Category"
                keyMetricValue="Descriptors (1,240)"
                updatedTimestamp="1 minute ago"
                tableData={mockCategoryData.map((c) => ({
                  label: c.category,
                  value: c.count,
                  category: 'Endpoint Category',
                }))}
              >
                <div className="h-52 mt-2">
                  <ResponsiveContainer width="100%" height="100%">
                    <BarChart data={mockCategoryData} layout="vertical">
                      <XAxis type="number" stroke="#4b5563" fontSize={10} />
                      <YAxis dataKey="category" type="category" stroke="#4b5563" fontSize={10} width={72} />
                      <Tooltip
                        contentStyle={{
                          backgroundColor: '#111827',
                          borderColor: 'rgba(255,255,255,0.06)',
                          borderRadius: '8px',
                          fontSize: '11px',
                        }}
                      />
                      <Bar dataKey="count" fill="#6366f1" radius={[0, 3, 3, 0]} />
                    </BarChart>
                  </ResponsiveContainer>
                </div>
              </ChartContainer>
            </div>
          </div>
        )}
      </div>
    </div>
  );
};

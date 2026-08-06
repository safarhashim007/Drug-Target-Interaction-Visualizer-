import React from 'react';
import { NavLink } from 'react-router-dom';
import {
  FlaskConical,
  Search,
  Sparkles,
  BrainCircuit,
  Target,
  Pill,
  Box,
  Filter,
  Network,
  Share2,
  Sliders,
  Activity,
  FileText,
  Settings,
} from 'lucide-react';

interface NavGroup {
  title: string;
  items: {
    name: string;
    path: string;
    icon: React.ElementType;
  }[];
}

const navGroups: NavGroup[] = [
  {
    title: 'Workspace',
    items: [
      { name: 'Workspace', path: '/', icon: FlaskConical },
      { name: 'Compound Search', path: '/compound-search', icon: Search },
      { name: 'AI Copilot', path: '/copilot', icon: Sparkles },
    ],
  },
  {
    title: 'Analysis',
    items: [
      { name: 'Molecular Intelligence', path: '/molecular-intelligence', icon: BrainCircuit },
      { name: 'Binding Affinity', path: '/binding-affinity', icon: Target },
      { name: 'ADMET Prediction', path: '/admet', icon: Pill },
      { name: 'Molecular Docking', path: '/docking', icon: Box },
      { name: 'Virtual Screening', path: '/virtual-screening', icon: Filter },
    ],
  },
  {
    title: 'Research',
    items: [
      { name: 'Knowledge Graph', path: '/knowledge-graph', icon: Network },
      { name: 'Drug Repurposing', path: '/drug-repurposing', icon: Share2 },
      { name: 'Lead Optimization', path: '/lead-optimization', icon: Sliders },
      { name: 'Dynamics Simulation', path: '/simulation', icon: Activity },
      { name: 'Scientific Reports', path: '/reports', icon: FileText },
    ],
  },
  {
    title: 'System',
    items: [
      { name: 'Settings', path: '/settings', icon: Settings },
    ],
  },
];

export const Sidebar: React.FC = () => {
  return (
    <aside className="w-52 bg-[#0a0f1a] border-r border-white/[0.06] flex flex-col h-screen sticky top-0 select-none">
      {/* Brand Header */}
      <div className="px-4 py-3 flex items-center gap-2.5 border-b border-white/[0.06]">
        <FlaskConical className="w-4 h-4 text-blue-400 stroke-[1.5]" />
        <span className="text-sm font-semibold text-gray-200 tracking-tight">DTIV</span>
      </div>

      {/* Navigation Sections */}
      <nav className="flex-1 overflow-y-auto px-2.5 py-3 space-y-4 scrollbar-thin">
        {navGroups.map((group) => (
          <div key={group.title} className="space-y-0.5">
            <h2 className="px-2.5 pb-1 text-[10px] font-medium text-gray-500 uppercase tracking-widest">
              {group.title}
            </h2>
            <div className="space-y-px">
              {group.items.map((item) => {
                const Icon = item.icon;
                return (
                  <NavLink
                    key={item.path}
                    to={item.path}
                    end={item.path === '/'}
                    className={({ isActive }) =>
                      `flex items-center gap-2 px-2.5 py-1.5 rounded-lg text-[12px] font-medium transition-colors duration-100 ${
                        isActive
                          ? 'bg-blue-600/10 text-blue-400 border-l-2 border-blue-500 -ml-px'
                          : 'text-gray-500 hover:text-gray-300 hover:bg-white/[0.03]'
                      }`
                    }
                  >
                    <Icon className="w-3.5 h-3.5 stroke-[1.5]" />
                    <span>{item.name}</span>
                  </NavLink>
                );
              })}
            </div>
          </div>
        ))}
      </nav>
    </aside>
  );
};

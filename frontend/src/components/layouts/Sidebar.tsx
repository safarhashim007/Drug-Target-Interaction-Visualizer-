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
    <aside className="w-52 bg-white border-r border-gray-200 flex flex-col h-screen sticky top-0 select-none shadow-xs">
      {/* Brand Header */}
      <div className="px-4 py-3 flex items-center gap-2.5 border-b border-gray-200">
        <FlaskConical className="w-4.5 h-4.5 text-emerald-700 stroke-[1.75]" />
        <span className="text-sm font-bold text-gray-900 tracking-tight">DTIV</span>
      </div>

      {/* Navigation Sections */}
      <nav className="flex-1 overflow-y-auto px-2.5 py-3 space-y-4 scrollbar-thin">
        {navGroups.map((group) => (
          <div key={group.title} className="space-y-0.5">
            <h2 className="px-2.5 pb-1 text-[10px] font-semibold text-gray-400 uppercase tracking-widest">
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
                          ? 'bg-emerald-50 text-emerald-700 border-l-2 border-emerald-600 font-semibold -ml-px'
                          : 'text-gray-600 hover:text-gray-900 hover:bg-gray-100'
                      }`
                    }
                  >
                    <Icon className="w-3.5 h-3.5 stroke-[1.75]" />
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

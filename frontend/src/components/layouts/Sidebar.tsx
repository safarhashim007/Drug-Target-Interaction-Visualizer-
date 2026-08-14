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
    <aside className="w-[200px] bg-white border-r border-gray-200/80 flex flex-col h-screen sticky top-0 select-none">
      {/* Brand Header */}
      <div className="px-4 py-3.5 flex items-center gap-2 border-b border-gray-100">
        <FlaskConical className="w-4 h-4 text-emerald-700 stroke-2 shrink-0" />
        <span className="text-sm font-semibold text-gray-900 tracking-tight">DTIV</span>
      </div>

      {/* Navigation Sections */}
      <nav className="flex-1 overflow-y-auto px-3 py-4 space-y-5">
        {navGroups.map((group) => (
          <div key={group.title}>
            <p className="px-2 pb-1.5 text-[10px] font-semibold text-gray-400 uppercase tracking-widest">
              {group.title}
            </p>
            <div className="space-y-0.5">
              {group.items.map((item) => {
                const Icon = item.icon;
                return (
                  <NavLink
                    key={item.path}
                    to={item.path}
                    end={item.path === '/'}
                    className={({ isActive }) =>
                      `flex items-center gap-2.5 px-2 py-1.5 rounded-md text-[12.5px] transition-colors duration-100 ${
                        isActive
                          ? 'bg-emerald-50 text-emerald-800 font-medium'
                          : 'text-gray-500 hover:text-gray-800 hover:bg-gray-50 font-normal'
                      }`
                    }
                  >
                    <Icon className="w-3.5 h-3.5 shrink-0" />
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

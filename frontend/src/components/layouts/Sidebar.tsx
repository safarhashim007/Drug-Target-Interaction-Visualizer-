import React from 'react';
import { NavLink } from 'react-router-dom';
import {
  FlaskConical,
  Search,
  Target,
  BrainCircuit,
  Pill,
  Box,
  Filter,
  Sparkles,
  FileText,
  Network,
  Share2,
  Sliders,
  Settings,
  MoreVertical,
  Dna,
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
      { name: 'Analysis Workspace', path: '/', icon: FlaskConical },
      { name: 'Target Library', path: '/knowledge-graph', icon: Target },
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
    title: 'AI Tools',
    items: [
      { name: 'AI Copilot', path: '/copilot', icon: Sparkles },
      { name: 'Research Reports', path: '/reports', icon: FileText },
    ],
  },
  {
    title: 'Research',
    items: [
      { name: 'Knowledge Graph', path: '/knowledge-graph', icon: Network },
      { name: 'Drug Repurposing', path: '/drug-repurposing', icon: Share2 },
      { name: 'Lead Optimization', path: '/lead-optimization', icon: Sliders },
    ],
  },
];

export const Sidebar: React.FC = () => {
  return (
    <aside className="w-[236px] my-3 ml-3 h-[calc(100vh-1.5rem)] sticky top-3 select-none z-20 flex flex-col rounded-2xl overflow-hidden shrink-0 floating-sidebar">
      {/* Brand Header */}
      <div className="px-5 py-5 flex items-center gap-3">
        <div className="w-9 h-9 rounded-xl bg-gradient-to-br from-emerald-600 to-teal-500 flex items-center justify-center shrink-0 shadow-md shadow-emerald-600/20 text-white">
          <FlaskConical className="w-5 h-5 stroke-[2]" />
        </div>
        <div className="min-w-0">
          <div className="flex items-center gap-1.5 leading-tight">
            <span className="text-[15px] font-bold text-gray-900 tracking-tight">Molevia</span>
            <span className="text-[10px] font-extrabold px-1.5 py-0.5 rounded-md bg-emerald-500/15 text-emerald-700 border border-emerald-500/20 tracking-wider">AI</span>
          </div>
          <span className="text-[10.5px] text-gray-400 font-medium tracking-tight block leading-tight mt-0.5">
            AI Drug Discovery
          </span>
        </div>
      </div>

      {/* Navigation Sections */}
      <nav className="flex-1 overflow-y-auto px-3.5 py-2 space-y-4 sidebar-no-scrollbar">
        {navGroups.map((group) => (
          <div key={group.title}>
            <p className="px-2.5 pb-1 text-[10px] font-bold text-gray-400/80 uppercase tracking-widest">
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
                      `flex items-center gap-2.5 px-3 py-2 rounded-xl text-[13px] transition-all duration-150 ${isActive
                        ? 'bg-emerald-500/15 text-emerald-800 font-semibold border border-emerald-500/20 shadow-xs'
                        : 'text-gray-600 hover:text-gray-900 hover:bg-white/60 font-normal'
                      }`
                    }
                  >
                    <Icon className="w-4 h-4 shrink-0 stroke-[1.65]" />
                    <span className="truncate">{item.name}</span>
                  </NavLink>
                );
              })}
            </div>
          </div>
        ))}
      </nav>

      {/* Footer */}
      <div className="px-4 py-3.5 border-t border-white/60 flex items-center justify-between text-[11px] text-gray-400 font-medium">
        <div className="flex items-center gap-2">
          <span className="w-2 h-2 rounded-full bg-emerald-500 animate-pulse" />
          <span className="font-mono text-gray-600 text-[11px]">Molevia AI v1.0.0</span>
        </div>
        <MoreVertical className="w-3.5 h-3.5 text-gray-400 cursor-pointer hover:text-gray-600" />
      </div>
    </aside>
  );
};

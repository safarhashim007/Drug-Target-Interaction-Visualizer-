import React from 'react';
import { NavLink } from 'react-router-dom';
import {
  LayoutDashboard,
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
    title: 'Discovery',
    items: [
      { name: 'Dashboard', path: '/', icon: LayoutDashboard },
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
    <aside className="w-64 bg-[#0d121f] border-r border-white/10 flex flex-col h-screen sticky top-0 select-none">
      {/* Brand Header */}
      <div className="p-4 flex items-center gap-3 border-b border-white/10">
        <div className="p-2 bg-blue-600/20 rounded-xl border border-blue-500/30 text-blue-400">
          <Sparkles className="w-4 h-4" />
        </div>
        <div>
          <h1 className="text-sm font-semibold text-white tracking-tight">DTIV Discovery</h1>
          <p className="text-[10px] tracking-wider text-gray-400 uppercase font-medium">macOS Scientific Suite</p>
        </div>
      </div>

      {/* Navigation Sections */}
      <nav className="flex-1 overflow-y-auto px-3 py-3 space-y-5 scrollbar-thin">
        {navGroups.map((group) => (
          <div key={group.title} className="space-y-1">
            <h2 className="px-3 text-[11px] font-semibold text-gray-400 uppercase tracking-widest">
              {group.title}
            </h2>
            <div className="space-y-0.5 mt-1">
              {group.items.map((item) => {
                const Icon = item.icon;
                return (
                  <NavLink
                    key={item.path}
                    to={item.path}
                    className={({ isActive }) =>
                      `flex items-center gap-2.5 px-3 py-1.5 rounded-lg text-xs font-medium transition-all duration-150 ${
                        isActive
                          ? 'bg-blue-600/15 text-blue-400 font-semibold border-l-2 border-blue-500 shadow-sm'
                          : 'text-gray-400 hover:text-gray-200 hover:bg-white/[0.04]'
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

      {/* Footer Profile / Status */}
      <div className="p-3 border-t border-white/10 bg-[#090d16]/60">
        <div className="flex items-center gap-2.5">
          <div className="w-7 h-7 rounded-lg bg-blue-950/80 border border-blue-500/30 flex items-center justify-center text-[10px] font-bold text-blue-300">
            AI
          </div>
          <div className="flex-1 min-w-0">
            <p className="text-xs font-medium text-gray-200 truncate">Medicinal Research</p>
            <p className="text-[10px] text-emerald-400 flex items-center gap-1 font-mono">
              <span className="w-1.5 h-1.5 rounded-full bg-emerald-400 animate-pulse"></span> Service Active
            </p>
          </div>
        </div>
      </div>
    </aside>
  );
};

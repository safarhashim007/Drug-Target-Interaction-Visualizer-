import React from 'react';
import { NavLink } from 'react-router-dom';
import {
  LayoutDashboard,
  Search,
  BrainCircuit,
  Pill,
  Target,
  Filter,
  Box,
  Network,
  Share2,
  Sliders,
  Activity,
  FileText,
  Settings,
  Sparkles,
} from 'lucide-react';

const navigationItems = [
  { name: 'Dashboard', path: '/', icon: LayoutDashboard },
  { name: 'AI Copilot', path: '/copilot', icon: Sparkles },
  { name: 'Compound Search', path: '/compound-search', icon: Search },
  { name: 'Molecular Intelligence', path: '/molecular-intelligence', icon: BrainCircuit },
  { name: 'ADMET Prediction', path: '/admet', icon: Pill },
  { name: 'Binding Affinity', path: '/binding-affinity', icon: Target },
  { name: 'Virtual Screening', path: '/virtual-screening', icon: Filter },
  { name: 'Molecular Docking', path: '/docking', icon: Box },
  { name: 'Knowledge Graph', path: '/knowledge-graph', icon: Network },
  { name: 'Drug Repurposing', path: '/drug-repurposing', icon: Share2 },
  { name: 'Lead Optimization', path: '/lead-optimization', icon: Sliders },
  { name: 'Dynamics Simulation', path: '/simulation', icon: Activity },
  { name: 'Scientific Reports', path: '/reports', icon: FileText },
  { name: 'Settings', path: '/settings', icon: Settings },
];


export const Sidebar: React.FC = () => {
  return (
    <aside className="w-64 bg-[#0d1322] border-r border-[#1f293d] flex flex-col h-screen sticky top-0">
      <div className="p-5 flex items-center gap-3 border-b border-[#1f293d]">
        <div className="p-2 bg-gradient-to-tr from-blue-600 to-indigo-600 rounded-lg shadow-lg shadow-blue-500/20">
          <Sparkles className="w-5 h-5 text-white" />
        </div>
        <div>
          <h1 className="text-base font-bold text-white tracking-wide">DTIV Discovery</h1>
          <p className="text-[10px] uppercase tracking-wider text-blue-400 font-semibold">Version 4.0 Platform</p>
        </div>
      </div>

      <nav className="flex-1 overflow-y-auto px-3 py-4 space-y-1">
        {navigationItems.map((item) => {
          const Icon = item.icon;
          return (
            <NavLink
              key={item.path}
              to={item.path}
              className={({ isActive }) =>
                `flex items-center gap-3 px-3 py-2.5 rounded-lg text-sm font-medium transition-all ${
                  isActive
                    ? 'bg-blue-600/15 text-blue-400 border border-blue-500/30 shadow-sm'
                    : 'text-gray-400 hover:text-gray-200 hover:bg-[#151d30]'
                }`
              }
            >
              <Icon className="w-4 h-4" />
              <span>{item.name}</span>
            </NavLink>
          );
        })}
      </nav>

      <div className="p-4 border-t border-[#1f293d] bg-[#090d16]">
        <div className="flex items-center gap-3">
          <div className="w-8 h-8 rounded-full bg-blue-900/60 border border-blue-500/30 flex items-center justify-center text-xs font-bold text-blue-300">
            AI
          </div>
          <div>
            <p className="text-xs font-semibold text-gray-200">Research Engineer</p>
            <p className="text-[10px] text-emerald-400 flex items-center gap-1 font-mono">
              <span className="w-1.5 h-1.5 rounded-full bg-emerald-400 animate-pulse"></span> Backend Connected
            </p>
          </div>
        </div>
      </div>
    </aside>
  );
};

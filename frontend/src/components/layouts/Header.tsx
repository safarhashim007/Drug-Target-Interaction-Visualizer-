import React from 'react';
import { useLocation } from 'react-router-dom';
import { FlaskConical } from 'lucide-react';

const routeLabels: Record<string, string> = {
  '/': 'Workspace',
  '/compound-search': 'Compound Search',
  '/copilot': 'AI Copilot',
  '/molecular-intelligence': 'Molecular Intelligence',
  '/binding-affinity': 'Binding Affinity',
  '/admet': 'ADMET Prediction',
  '/docking': 'Molecular Docking',
  '/virtual-screening': 'Virtual Screening',
  '/knowledge-graph': 'Knowledge Graph',
  '/drug-repurposing': 'Drug Repurposing',
  '/lead-optimization': 'Lead Optimization',
  '/simulation': 'Dynamics Simulation',
  '/reports': 'Scientific Reports',
  '/settings': 'Settings',
};

export const Header: React.FC = () => {
  const location = useLocation();
  const currentLabel = routeLabels[location.pathname] || 'DTIV';

  return (
    <header className="h-11 bg-white/90 backdrop-blur-sm border-b border-gray-200 px-5 flex items-center justify-between sticky top-0 z-30 select-none shadow-2xs">
      <div className="flex items-center gap-2 text-sm">
        <FlaskConical className="w-3.5 h-3.5 text-emerald-700 stroke-[1.75]" />
        <span className="text-gray-400 font-medium">DTIV</span>
        <span className="text-gray-300">/</span>
        <span className="text-gray-900 font-semibold">{currentLabel}</span>
      </div>

      <span className="px-2.5 py-0.5 rounded-full text-[11px] font-mono font-semibold bg-emerald-50 border border-emerald-200 text-emerald-700">
        v1.0.0
      </span>
    </header>
  );
};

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
    <header className="h-11 bg-[#0a0f1a]/80 backdrop-blur-sm border-b border-white/[0.06] px-5 flex items-center justify-between sticky top-0 z-30 select-none">
      <div className="flex items-center gap-2 text-sm">
        <FlaskConical className="w-3.5 h-3.5 text-gray-500 stroke-[1.5]" />
        <span className="text-gray-500 font-medium">DTIV</span>
        <span className="text-gray-600">/</span>
        <span className="text-gray-200 font-medium">{currentLabel}</span>
      </div>

      <span className="px-2 py-0.5 rounded-md text-[10px] font-mono font-medium bg-white/[0.03] border border-white/[0.06] text-gray-500">
        v1.0.0
      </span>
    </header>
  );
};

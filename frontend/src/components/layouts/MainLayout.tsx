import React from 'react';
import { Outlet, useLocation, useNavigate } from 'react-router-dom';
import { Bell, Command, Search, Settings } from 'lucide-react';
import { Sidebar } from './Sidebar';
import { useAppStore } from '@/store/useAppStore';

const titles: Record<string, [string, string]> = {
  '/': ['Decision dossier', 'Frame an experiment, inspect the evidence, then choose the next assay.'],
  '/molecular-intelligence': ['Molecular intelligence', 'Interrogate an evidence-aware interaction hypothesis.'],
  '/binding-affinity': ['Affinity dossier', 'Explore the affinity signal with its confidence limits.'],
  '/admet': ['ADMET dossier', 'Review exploratory property and risk signals.'],
  '/docking': ['Spatial dossier', 'Inspect molecular context; this is not a native docking claim.'],
  '/virtual-screening': ['Screening dossier', 'Prioritise candidates while keeping evidence and uncertainty visible.'],
  '/compound-search': ['Compound dossier', 'Resolve a molecule and review its structural record.'],
  '/copilot': ['Research copilot', 'Run a guided workflow or ask a question in the active research context.'],
  '/knowledge-graph': ['Target landscape', 'Explore connected target, compound and disease evidence.'],
  '/drug-repurposing': ['Repurposing dossier', 'Review evidence-led repositioning opportunities.'],
  '/lead-optimization': ['Lead optimisation', 'Inspect candidate modifications with their trade-offs.'],
  '/simulation': ['Simulation dossier', 'Review the active computational simulation context.'],
  '/reports': ['Research records', 'Create a transparent, exportable analysis record.'],
  '/settings': ['Research environment', 'Review the active platform configuration and computational context.'],
  '/notifications': ['Research updates', 'Review activity and system notifications.'],
  '/profile': ['Research profile', 'Manage your workspace identity and preferences.'],
};

export const MainLayout: React.FC = () => {
  const navigate = useNavigate();
  const location = useLocation();
  const { notifications } = useAppStore();
  const [title, subtitle] = titles[location.pathname] || ['Research dossier', 'Explore computational evidence with appropriate limits.'];
  const unread = notifications.filter((notification) => !notification.read).length;

  return (
    <div className="app-shell flex min-h-screen">
      <Sidebar />
      <div className="app-frame min-w-0 flex-1">
        <header className="app-topbar">
          <div className="min-w-0">
            <div className="eyebrow"><span className="eyebrow-dot" /> Molevia research · active decision</div>
            <h1>{title}</h1>
            <p>{subtitle}</p>
          </div>
          <div className="topbar-actions">
            <button onClick={() => navigate('/copilot')} className="command-button" aria-label="Open Molevia Copilot"><Command className="h-4 w-4" /><span>Ask Molevia</span></button>
            <button onClick={() => navigate('/compound-search')} className="icon-button" aria-label="Search compounds"><Search className="h-4 w-4" /></button>
            <button onClick={() => navigate('/notifications')} className="icon-button notification-button" aria-label="Notifications"><Bell className="h-4 w-4" />{unread > 0 && <span />}</button>
            <button onClick={() => navigate('/settings')} className="icon-button" aria-label="Settings"><Settings className="h-4 w-4" /></button>
            <button onClick={() => navigate('/profile')} className="profile-button" aria-label="Open profile">SH</button>
          </div>
        </header>
        <main className="main-content"><Outlet /></main>
      </div>
    </div>
  );
};

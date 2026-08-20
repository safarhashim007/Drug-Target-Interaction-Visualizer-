import React from 'react';
import { NavLink } from 'react-router-dom';
import { Atom, BrainCircuit, Box, FileText, Filter, FlaskConical, Network, Pill, Share2, Sliders, Sparkles, Target, MoreHorizontal } from 'lucide-react';

interface NavGroup { title: string; items: { name: string; path: string; icon: React.ElementType }[]; }

const navGroups: NavGroup[] = [
  { title: 'Explore', items: [{ name: 'Command centre', path: '/', icon: FlaskConical }, { name: 'Target library', path: '/knowledge-graph', icon: Target }] },
  { title: 'Investigate', items: [{ name: 'Molecular intelligence', path: '/molecular-intelligence', icon: BrainCircuit }, { name: 'Binding affinity', path: '/binding-affinity', icon: Atom }, { name: 'ADMET profile', path: '/admet', icon: Pill }, { name: 'Spatial context', path: '/docking', icon: Box }, { name: 'Virtual screening', path: '/virtual-screening', icon: Filter }] },
  { title: 'Workflows', items: [{ name: 'Research copilot', path: '/copilot', icon: Sparkles }, { name: 'Research records', path: '/reports', icon: FileText }, { name: 'Knowledge graph', path: '/knowledge-graph', icon: Network }, { name: 'Repurposing', path: '/drug-repurposing', icon: Share2 }, { name: 'Lead optimisation', path: '/lead-optimization', icon: Sliders }] },
];

export const Sidebar: React.FC = () => (
  <aside className="floating-sidebar" aria-label="Primary navigation">
    <div className="rail-brand"><div className="brand-mark"><FlaskConical /></div><div className="rail-copy"><strong>Molevia</strong><span>Discovery OS</span></div></div>
    <nav>{navGroups.map((group) => <section key={group.title}><p>{group.title}</p><div>{group.items.map(({ name, path, icon: Icon }) => <NavLink key={`${path}-${name}`} to={path} end={path === '/'} title={name}><Icon /><span>{name}</span></NavLink>)}</div></section>)}</nav>
    <div className="rail-footer"><span className="system-status" /><div className="rail-copy"><strong>Research beta</strong><span>Not for clinical decisions</span></div><MoreHorizontal /></div>
  </aside>
);

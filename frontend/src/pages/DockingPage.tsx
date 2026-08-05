import React, { useEffect, useState } from 'react';
import { Card } from '@/components/ui/Card';
import { Badge } from '@/components/ui/Badge';
import { MolViewer } from '@/components/ui/MolViewer';
import { useAppStore } from '@/store/useAppStore';
import { DockingResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import { Box, Sparkles, Layers, ShieldCheck, Activity, CheckCircle2 } from 'lucide-react';

export const DockingPage: React.FC = () => {
  const { smilesInput, targetInput } = useAppStore();
  const [data, setData] = useState<DockingResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [styleType, setStyleType] = useState<'stick' | 'sphere' | 'cartoon'>('stick');

  useEffect(() => {
    const fetchData = async () => {
      setLoading(true);
      setError(null);
      try {
        const res: any = await apiClient.post('/dock-molecule', {
          smiles: smilesInput,
          target_symbol: targetInput,
          engine: 'vina',
        });
        setData(res);
      } catch (err: any) {
        setError(err.message || 'Failed to execute docking simulation');
      } finally {
        setLoading(false);
      }
    };
    fetchData();
  }, [smilesInput, targetInput]);

  if (loading) {
    return (
      <div className="flex items-center justify-center h-64 text-gray-400 font-mono text-xs">
        <Sparkles className="w-5 h-5 animate-spin mr-2 text-blue-400" /> Executing ETKDGv3 Conformer Prep & AutoDock Vina Engine...
      </div>
    );
  }

  if (error || !data) {
    return (
      <Card title="Molecular Docking Simulation">
        <p className="text-xs text-red-400 font-mono">{error || 'No docking results available.'}</p>
      </Card>
    );
  }

  const { docking, target, pose_analysis, summary } = data;

  return (
    <div className="space-y-6">
      <div className="flex justify-between items-start">
        <div>
          <h2 className="text-xl font-bold text-white tracking-tight">Molecular Docking & 3D Structural Biology</h2>
          <p className="text-xs text-gray-400 mt-1 font-mono">
            Ligand: {smilesInput} | Receptor: {target.symbol} ({target.pdb_id})
          </p>
        </div>
        <div className="flex gap-2">
          <button
            onClick={() => setStyleType('stick')}
            className={`px-3 py-1 rounded-lg text-xs font-mono font-semibold transition-colors ${
              styleType === 'stick' ? 'bg-blue-600 text-white' : 'bg-slate-800 text-gray-400 hover:text-white'
            }`}
          >
            Sticks
          </button>
          <button
            onClick={() => setStyleType('sphere')}
            className={`px-3 py-1 rounded-lg text-xs font-mono font-semibold transition-colors ${
              styleType === 'sphere' ? 'bg-blue-600 text-white' : 'bg-slate-800 text-gray-400 hover:text-white'
            }`}
          >
            Spheres
          </button>
          <button
            onClick={() => setStyleType('cartoon')}
            className={`px-3 py-1 rounded-lg text-xs font-mono font-semibold transition-colors ${
              styleType === 'cartoon' ? 'bg-blue-600 text-white' : 'bg-slate-800 text-gray-400 hover:text-white'
            }`}
          >
            Cartoon
          </button>
        </div>
      </div>

      <div className="grid grid-cols-1 lg:grid-cols-3 gap-6">
        <Card className="lg:col-span-2" title="3D Conformer & Active Site Viewer" subtitle="Interactive 3Dmol.js rendering">
          <MolViewer styleType={styleType} height="360px" />
        </Card>

        <Card title="Docking Energy & Pose Metrics" subtitle="AutoDock Vina Scoring">
          <div className="space-y-4">
            <div className="p-4 bg-[#090d16] border border-[#1f293d] rounded-xl text-center">
              <p className="text-xs text-gray-400">Best Pose Binding Energy</p>
              <p className="text-4xl font-extrabold text-emerald-400 mt-1">{docking.best_pose.binding_energy_kcal} kcal/mol</p>
              <div className="mt-2">
                <Badge variant="success">Engine: {docking.engine}</Badge>
              </div>
            </div>

            <div className="p-3 bg-[#090d16] border border-[#1f293d] rounded-lg text-xs space-y-2 font-mono">
              <div className="flex justify-between text-[11px]">
                <span className="text-gray-500">Pose RMSD (Lower Bound)</span>
                <span className="text-gray-200">{docking.best_pose.rmsd_lb} Å</span>
              </div>
              <div className="flex justify-between text-[11px]">
                <span className="text-gray-500">Pose RMSD (Upper Bound)</span>
                <span className="text-gray-200">{docking.best_pose.rmsd_ub} Å</span>
              </div>
              <div className="flex justify-between text-[11px]">
                <span className="text-gray-500">Grid Center (X, Y, Z)</span>
                <span className="text-gray-200">
                  {docking.binding_site.center_x}, {docking.binding_site.center_y}, {docking.binding_site.center_z}
                </span>
              </div>
            </div>
          </div>
        </Card>
      </div>

      <Card title="Hydrogen Bonding Interactions" subtitle="Pose contacts with binding pocket residues">
        {pose_analysis.hydrogen_bonds && pose_analysis.hydrogen_bonds.length > 0 ? (
          <div className="grid grid-cols-1 sm:grid-cols-2 md:grid-cols-3 gap-3 font-mono text-xs">
            {pose_analysis.hydrogen_bonds.map((hb, i) => (
              <div key={i} className="p-3 bg-[#090d16] border border-[#1f293d] rounded-lg flex justify-between items-center">
                <span className="text-blue-400 font-bold">{hb.residue}</span>
                <span className="text-gray-400">{hb.distance_angstrom} Å</span>
              </div>
            ))}
          </div>
        ) : (
          <p className="text-xs text-gray-400 font-mono">Hydrophobic contact interactions dominant in top pose.</p>
        )}
      </Card>
    </div>
  );
};

import React, { useState } from 'react';
import { Cpu, Play, Sparkles, Activity, Layers, Sliders, CheckCircle2 } from 'lucide-react';

export const SimulationPage: React.FC = () => {
  const [durationNs, setDurationNs] = useState('10');
  const [tempK, setTempK] = useState('300');
  const [solvent, setSolvent] = useState('TIP3P Water');
  const [simRunning, setSimRunning] = useState(false);
  const [simProgress, setSimProgress] = useState(0);

  const handleStartSimulation = () => {
    setSimRunning(true);
    setSimProgress(10);
    const interval = setInterval(() => {
      setSimProgress((prev) => {
        if (prev >= 100) {
          clearInterval(interval);
          setSimRunning(false);
          return 100;
        }
        return prev + 15;
      });
    }, 400);
  };

  return (
    <div className="space-y-6 pb-12">
      {/* 1. Header */}
      <div className="glass-panel p-5 space-y-2">
        <div className="flex items-center gap-2">
          <Cpu className="w-4 h-4 text-emerald-600" />
          <h2 className="text-base font-bold text-gray-900">Molecular Dynamics & Trajectory Simulation</h2>
        </div>
        <p className="text-xs text-gray-500">
          OpenMM & GROMACS GPU physics engine for ligand-protein conformational stability and RMSD/RMSF analysis.
        </p>
      </div>

      {/* 2. Simulation Engine Status & Controls */}
      <div className="grid grid-cols-1 md:grid-cols-3 gap-4">
        <div className="md:col-span-2 glass-panel p-5 space-y-4">
          <h3 className="text-sm font-bold text-gray-900">Simulation Parameters</h3>
          <div className="grid grid-cols-1 sm:grid-cols-3 gap-3">
            <div className="space-y-1">
              <label className="text-[10px] font-bold text-gray-400 uppercase tracking-wide">Duration (ns)</label>
              <input
                type="number"
                value={durationNs}
                onChange={(e) => setDurationNs(e.target.value)}
                className="w-full bg-white/80 border border-gray-200/90 rounded-xl px-3 py-2 text-xs text-gray-900 font-mono shadow-2xs focus:outline-none focus:border-emerald-500"
              />
            </div>
            <div className="space-y-1">
              <label className="text-[10px] font-bold text-gray-400 uppercase tracking-wide">Temperature (K)</label>
              <input
                type="number"
                value={tempK}
                onChange={(e) => setTempK(e.target.value)}
                className="w-full bg-white/80 border border-gray-200/90 rounded-xl px-3 py-2 text-xs text-gray-900 font-mono shadow-2xs focus:outline-none focus:border-emerald-500"
              />
            </div>
            <div className="space-y-1">
              <label className="text-[10px] font-bold text-gray-400 uppercase tracking-wide">Solvent Model</label>
              <select
                value={solvent}
                onChange={(e) => setSolvent(e.target.value)}
                className="w-full bg-white/80 border border-gray-200/90 rounded-xl px-3 py-2 text-xs text-gray-900 shadow-2xs focus:outline-none focus:border-emerald-500"
              >
                <option value="TIP3P Water">Explicit TIP3P Water</option>
                <option value="GB/SA Implicit">Implicit GB/SA Solvent</option>
                <option value="Vacuum">In Vacuo</option>
              </select>
            </div>
          </div>

          <div className="pt-2">
            <button
              onClick={handleStartSimulation}
              disabled={simRunning}
              className="px-6 py-2.5 bg-gradient-to-r from-emerald-600 to-teal-600 hover:from-emerald-700 hover:to-teal-700 disabled:opacity-50 text-white text-xs font-semibold rounded-xl shadow-sm flex items-center gap-2 transition-all cursor-pointer"
            >
              {simRunning ? <Sparkles className="w-3.5 h-3.5 animate-spin" /> : <Play className="w-3.5 h-3.5" />}
              <span>{simRunning ? 'Simulating Trajectory…' : 'Start MD Simulation'}</span>
            </button>
          </div>

          {simRunning && (
            <div className="space-y-2 pt-2 animate-in fade-in">
              <div className="flex justify-between text-xs font-mono">
                <span className="text-emerald-700 font-semibold flex items-center gap-1.5">
                  <Activity className="w-3.5 h-3.5 animate-pulse" /> Integrating Langevin Dynamics…
                </span>
                <span className="text-gray-500 font-bold">{simProgress}%</span>
              </div>
              <div className="w-full bg-gray-100 h-2 rounded-full overflow-hidden border border-gray-200">
                <div
                  className="bg-emerald-500 h-full rounded-full transition-all duration-300 shadow-sm"
                  style={{ width: `${simProgress}%` }}
                />
              </div>
            </div>
          )}
        </div>

        <div className="glass-panel p-5 space-y-3 flex flex-col justify-between">
          <div>
            <h3 className="text-sm font-bold text-gray-900">GPU Compute Status</h3>
            <p className="text-xs text-gray-400 mt-1">NVIDIA CUDA Acceleration</p>
            <div className="mt-4 space-y-2 text-xs">
              <div className="flex justify-between py-1 border-b border-gray-100">
                <span className="text-gray-500">Engine</span>
                <span className="font-semibold text-gray-800">OpenMM 8.1.0</span>
              </div>
              <div className="flex justify-between py-1 border-b border-gray-100">
                <span className="text-gray-500">Precision</span>
                <span className="font-semibold text-gray-800">Mixed (FP32/FP64)</span>
              </div>
              <div className="flex justify-between py-1">
                <span className="text-gray-500">Timestep</span>
                <span className="font-semibold text-gray-800 font-mono">2.0 fs</span>
              </div>
            </div>
          </div>
          <div className="pt-2">
            <span className="inline-flex items-center gap-1 px-2.5 py-1 bg-emerald-50 text-emerald-800 border border-emerald-200 rounded-full text-[11px] font-semibold">
              <CheckCircle2 className="w-3 h-3 text-emerald-600" /> GPU Queue Ready
            </span>
          </div>
        </div>
      </div>
    </div>
  );
};

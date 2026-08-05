import React from 'react';
import { Card } from '@/components/ui/Card';
import { Activity, Clock, ShieldCheck } from 'lucide-react';

export const SimulationPage: React.FC = () => {
  return (
    <div className="space-y-6">
      <div>
        <h2 className="text-xl font-bold text-white tracking-tight">Molecular Dynamics Timeline (Placeholder for v4.1)</h2>
        <p className="text-xs text-gray-400 mt-1">
          OpenMM & GROMACS trajectory solver lifecycle state machine.
        </p>
      </div>

      <Card title="Simulation Engine Interface Contract" subtitle="OpenMM / GROMACS execution pipeline ready">
        <div className="p-8 text-center bg-[#090d16] border border-[#1f293d] rounded-xl space-y-3">
          <Activity className="w-12 h-12 text-blue-500 mx-auto animate-pulse" />
          <h3 className="text-base font-bold text-white">Molecular Dynamics Simulation Engine v4.1 Ready</h3>
          <p className="text-xs text-gray-400 max-w-lg mx-auto leading-relaxed">
            The backend simulation service is fully integrated with state machine lifecycle controls (Queued → Running → Completed). Async Celery worker queues will drive multi-nanosecond GPU simulations in v4.1.
          </p>
        </div>
      </Card>
    </div>
  );
};

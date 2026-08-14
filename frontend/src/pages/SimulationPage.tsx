import React from 'react';
import { Cpu } from 'lucide-react';

export const SimulationPage: React.FC = () => {
  return (
    <div className="space-y-8">
      <div>
        <h2 className="text-lg font-semibold text-gray-900">Dynamics Simulation</h2>
        <p className="text-sm text-gray-500 mt-0.5">
          OpenMM & GROMACS trajectory solver with GPU simulation pipeline.
        </p>
      </div>

      <div className="bg-white rounded-xl border border-gray-200/70 p-10 text-center">
        <div className="w-12 h-12 rounded-full bg-emerald-50 border border-emerald-200 flex items-center justify-center mx-auto mb-4">
          <Cpu className="w-6 h-6 animate-pulse text-emerald-700" />
        </div>
        <h3 className="text-base font-semibold text-gray-900 mb-2">Simulation Engine v4.1 Ready</h3>
        <p className="text-sm text-gray-500 max-w-md mx-auto leading-relaxed">
          Backend simulation service is fully integrated with state machine lifecycle controls
          (Queued → Running → Completed). Async Celery worker queues drive multi-nanosecond GPU simulations.
        </p>
      </div>
    </div>
  );
};

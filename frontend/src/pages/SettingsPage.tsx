import React from 'react';
import { Settings as SettingsIcon, Database, Shield, Server, Activity, CheckCircle2 } from 'lucide-react';

export const SettingsPage: React.FC = () => {
  return (
    <div className="space-y-6 pb-12">
      {/* 1. Header */}
      <div className="glass-panel p-5 space-y-2">
        <div className="flex items-center gap-2">
          <SettingsIcon className="w-4 h-4 text-emerald-600" />
          <h2 className="text-base font-bold text-gray-900">Platform Settings & Computational Environment</h2>
        </div>
        <p className="text-xs text-gray-500">
          Configure API endpoints, high-performance caching layers, model inference pipelines, and cluster parameters.
        </p>
      </div>

      {/* 2. Settings Grid */}
      <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
        {/* Ingress Config */}
        <div className="glass-panel p-5 space-y-4">
          <div className="flex items-center justify-between pb-2 border-b border-gray-100">
            <div className="flex items-center gap-2">
              <Server className="w-4 h-4 text-emerald-600" />
              <h3 className="text-sm font-bold text-gray-900">API Ingress & Endpoints</h3>
            </div>
            <span className="px-2 py-0.5 bg-emerald-50 text-emerald-800 text-[10px] font-bold rounded-full">Active</span>
          </div>

          <div className="space-y-3 font-mono text-xs">
            <div>
              <label className="text-gray-400 text-[10px] uppercase font-bold tracking-wide">API Base URL</label>
              <input
                type="text"
                readOnly
                value="/api/v1"
                className="w-full mt-1 bg-white/80 border border-gray-200/90 rounded-xl p-2.5 text-gray-800 font-semibold shadow-2xs"
              />
            </div>
            <div>
              <label className="text-gray-400 text-[10px] uppercase font-bold tracking-wide">Request Timeout</label>
              <input
                type="text"
                readOnly
                value="30,000 ms (High-Throughput Pool)"
                className="w-full mt-1 bg-white/80 border border-gray-200/90 rounded-xl p-2.5 text-gray-800 font-semibold shadow-2xs"
              />
            </div>
          </div>
        </div>

        {/* Caching & Persistence */}
        <div className="glass-panel p-5 space-y-4">
          <div className="flex items-center justify-between pb-2 border-b border-gray-100">
            <div className="flex items-center gap-2">
              <Database className="w-4 h-4 text-emerald-600" />
              <h3 className="text-sm font-bold text-gray-900">Caching & Memory Store</h3>
            </div>
            <span className="px-2 py-0.5 bg-emerald-50 text-emerald-800 text-[10px] font-bold rounded-full">Optimized</span>
          </div>

          <div className="space-y-3 font-mono text-xs">
            <div>
              <label className="text-gray-400 text-[10px] uppercase font-bold tracking-wide">Primary Cache Engine</label>
              <input
                type="text"
                readOnly
                value="In-Memory Thread-Safe Cache (TTL: 3600s)"
                className="w-full mt-1 bg-emerald-50/70 border border-emerald-200/70 rounded-xl p-2.5 text-emerald-900 font-bold shadow-2xs"
              />
            </div>
            <div>
              <label className="text-gray-400 text-[10px] uppercase font-bold tracking-wide">Persistent Database</label>
              <input
                type="text"
                readOnly
                value="SQLite / Local File Repository"
                className="w-full mt-1 bg-white/80 border border-gray-200/90 rounded-xl p-2.5 text-gray-800 font-semibold shadow-2xs"
              />
            </div>
          </div>
        </div>
      </div>
    </div>
  );
};

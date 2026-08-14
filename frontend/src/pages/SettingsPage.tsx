import React from 'react';
import { Card } from '@/components/ui/Card';
import { Settings as SettingsIcon, Database, Shield, Server, Activity } from 'lucide-react';

export const SettingsPage: React.FC = () => {
  return (
    <div className="space-y-6">
      <div>
        <h2 className="text-xl font-bold text-gray-900 tracking-tight">Platform Settings & Configurations</h2>
        <p className="text-xs text-gray-500 mt-1">
          Configure API endpoints, cache settings, model registry paths, and system parameters.
        </p>
      </div>

      <div className="grid grid-cols-1 md:grid-cols-2 gap-6">
        <Card title="API Ingress Configuration" subtitle="REST API base URL & timeout settings">
          <div className="space-y-3 font-mono text-xs">
            <div>
              <label className="text-gray-500 text-[10px] uppercase font-semibold">API Base URL</label>
              <input
                type="text"
                readOnly
                value="http://localhost:5000/api/v1"
                className="w-full mt-1 bg-[#f3f4f6] border border-gray-200 rounded-lg p-2.5 text-gray-900 font-semibold"
              />
            </div>
            <div>
              <label className="text-gray-500 text-[10px] uppercase font-semibold">Request Timeout</label>
              <input
                type="text"
                readOnly
                value="30,000 ms"
                className="w-full mt-1 bg-[#f3f4f6] border border-gray-200 rounded-lg p-2.5 text-gray-900 font-semibold"
              />
            </div>
          </div>
        </Card>

        <Card title="Caching & Persistence Strategy" subtitle="Hybrid Repository configuration">
          <div className="space-y-3 font-mono text-xs">
            <div>
              <label className="text-gray-500 text-[10px] uppercase font-semibold">Primary Cache Backend</label>
              <input
                type="text"
                readOnly
                value="Redis 7.x (redis://localhost:6379/0)"
                className="w-full mt-1 bg-emerald-50/70 border border-emerald-200 rounded-lg p-2.5 text-emerald-800 font-bold"
              />
            </div>
            <div>
              <label className="text-gray-500 text-[10px] uppercase font-semibold">Fallback Cache</label>
              <input
                type="text"
                readOnly
                value="Thread-Safe InMemoryCacheRepository (5,000 Max Items)"
                className="w-full mt-1 bg-[#f3f4f6] border border-gray-200 rounded-lg p-2.5 text-gray-700"
              />
            </div>
          </div>
        </Card>
      </div>
    </div>
  );
};

import React from 'react';

interface MetricCardProps {
  label: string;
  value: string | number;
  subtext?: string;
  icon?: React.ReactNode;
  trend?: 'up' | 'down' | 'neutral';
  color?: string;
}

export const MetricCard: React.FC<MetricCardProps> = ({
  label,
  value,
  subtext,
  icon,
}) => {
  return (
    <div className="bg-white border border-gray-200 rounded-xl p-4 flex items-start justify-between shadow-xs transition-all duration-150">
      <div className="space-y-1">
        <p className="text-[11px] uppercase tracking-wider text-gray-500 font-semibold">{label}</p>
        <p className="text-xl font-bold text-gray-900 tracking-tight font-mono">{value}</p>
        {subtext && <p className="text-[11px] text-gray-500">{subtext}</p>}
      </div>
      {icon && (
        <div className="p-2 rounded-lg bg-emerald-50 border border-emerald-100 text-emerald-700">
          {icon}
        </div>
      )}
    </div>
  );
};

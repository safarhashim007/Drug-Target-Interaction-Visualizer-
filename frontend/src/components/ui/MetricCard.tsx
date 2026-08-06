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
    <div className="bg-[#111827] border border-white/[0.06] rounded-xl p-4 flex items-start justify-between shadow-sm transition-all duration-150">
      <div className="space-y-1">
        <p className="text-[11px] uppercase tracking-wider text-gray-400 font-medium">{label}</p>
        <p className="text-xl font-semibold text-white tracking-tight font-mono">{value}</p>
        {subtext && <p className="text-[11px] text-gray-400">{subtext}</p>}
      </div>
      {icon && (
        <div className="p-2 rounded-xl bg-white/[0.04] border border-white/5 text-gray-400">
          {icon}
        </div>
      )}
    </div>
  );
};

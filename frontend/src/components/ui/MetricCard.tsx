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
  color = 'text-blue-400',
}) => {
  return (
    <div className="bg-[#111827] border border-[#1f293d] rounded-xl p-4 flex items-center justify-between shadow-md">
      <div>
        <p className="text-xs uppercase tracking-wider text-gray-400 font-medium">{label}</p>
        <p className={`text-2xl font-bold mt-1 text-white`}>{value}</p>
        {subtext && <p className="text-xs text-gray-500 mt-1">{subtext}</p>}
      </div>
      {icon && <div className={`p-3 rounded-lg bg-gray-800/60 ${color}`}>{icon}</div>}
    </div>
  );
};

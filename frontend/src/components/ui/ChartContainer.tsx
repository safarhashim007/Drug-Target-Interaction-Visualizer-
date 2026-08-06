import React, { useState } from 'react';
import { Table, BarChart3, Clock } from 'lucide-react';

interface ChartDataRow {
  label: string;
  value: string | number;
  category?: string;
}

interface ChartContainerProps {
  title: string;
  explanation: string;
  keyMetricLabel: string;
  keyMetricValue: string | number;
  updatedTimestamp?: string;
  tableData?: ChartDataRow[];
  children: React.ReactNode;
}

export const ChartContainer: React.FC<ChartContainerProps> = ({
  title,
  explanation,
  keyMetricLabel,
  keyMetricValue,
  updatedTimestamp = 'Just now',
  tableData = [],
  children,
}) => {
  const [showTable, setShowTable] = useState(false);

  return (
    <div
      className="bg-[#111827] border border-white/[0.06] rounded-xl p-5 shadow-sm space-y-4 text-gray-200"
      role="region"
      aria-label={title}
    >
      {/* Header */}
      <div className="flex items-start justify-between gap-4">
        <div>
          <h3 className="text-sm font-semibold text-white tracking-tight">{title}</h3>
          <p className="text-xs text-gray-400 mt-0.5">{explanation}</p>
        </div>

        <button
          onClick={() => setShowTable(!showTable)}
          aria-expanded={showTable}
          aria-label={`Toggle accessible data table for ${title}`}
          className="flex items-center gap-1.5 px-2.5 py-1 rounded-lg bg-white/[0.05] hover:bg-white/[0.1] border border-white/10 text-xs text-gray-300 font-medium transition-colors focus:outline-none focus:ring-2 focus:ring-blue-500 focus:ring-offset-2 focus:ring-offset-[#0f1422]"
        >

          {showTable ? (
            <>
              <BarChart3 className="w-3.5 h-3.5" />
              View Chart
            </>
          ) : (
            <>
              <Table className="w-3.5 h-3.5" />
              View Data
            </>
          )}
        </button>
      </div>

      {/* Key Metric & Timestamp Sub-bar */}
      <div className="flex items-center justify-between text-xs py-2 px-3 bg-white/[0.02] border border-white/5 rounded-xl">
        <div className="flex items-center gap-2">
          <span className="text-gray-400 font-medium">{keyMetricLabel}:</span>
          <span className="font-semibold text-blue-400 font-mono">{keyMetricValue}</span>
        </div>
        <div className="flex items-center gap-1 text-[11px] text-gray-400 font-mono">
          <Clock className="w-3 h-3" />
          <span>Updated {updatedTimestamp}</span>
        </div>
      </div>

      {/* View Switching: Chart vs Table */}
      {showTable && tableData.length > 0 ? (
        <div className="overflow-x-auto max-h-64 scrollbar-thin">
          <table className="w-full text-left text-xs border-collapse">
            <thead>
              <tr className="border-b border-white/10 text-gray-400 uppercase tracking-wider text-[10px]">
                <th className="py-2 px-3 font-semibold">Parameter / Entry</th>
                <th className="py-2 px-3 font-semibold text-right">Value</th>
                {tableData[0]?.category && <th className="py-2 px-3 font-semibold">Category</th>}
              </tr>
            </thead>
            <tbody className="divide-y divide-white/5 font-mono">
              {tableData.map((row, idx) => (
                <tr key={idx} className="hover:bg-white/[0.02]">
                  <td className="py-2 px-3 text-gray-300">{row.label}</td>
                  <td className="py-2 px-3 text-right text-blue-300 font-semibold">{row.value}</td>
                  {row.category && <td className="py-2 px-3 text-gray-400 text-[11px]">{row.category}</td>}
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      ) : (
        <div className="w-full">{children}</div>
      )}
    </div>
  );
};

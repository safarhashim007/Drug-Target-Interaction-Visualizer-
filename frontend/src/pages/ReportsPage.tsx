import React from 'react';
import { Card } from '@/components/ui/Card';
import { FileText, Download, FileSpreadsheet, FileCode } from 'lucide-react';
import { useAppStore } from '@/store/useAppStore';

export const ReportsPage: React.FC = () => {
  const { smilesInput, targetInput } = useAppStore();

  const handleDownload = (format: string) => {
    alert(`Downloading scientific report in ${format.toUpperCase()} format for ${targetInput}...`);
  };

  return (
    <div className="space-y-6">
      <div>
        <h2 className="text-xl font-bold text-white tracking-tight">Scientific Reports & Multi-Format Exports</h2>
        <p className="text-xs text-gray-400 mt-1">
          Export publication-ready scientific reports in Markdown, CSV, JSON, and PDF formats.
        </p>
      </div>

      <div className="grid grid-cols-1 md:grid-cols-3 gap-6">
        <Card title="Markdown SAR & MedChem Report" subtitle="Complete scientific analysis summary">
          <div className="space-y-4 text-center py-4">
            <FileText className="w-12 h-12 text-blue-400 mx-auto" />
            <button
              onClick={() => handleDownload('markdown')}
              className="w-full py-2 bg-blue-600 hover:bg-blue-500 text-white text-xs font-semibold rounded-lg transition-colors flex items-center justify-center gap-2"
            >
              <Download className="w-4 h-4" /> Download Markdown (.md)
            </button>
          </div>
        </Card>

        <Card title="CSV Candidate Rankings" subtitle="Virtual screening & optimization datasets">
          <div className="space-y-4 text-center py-4">
            <FileSpreadsheet className="w-12 h-12 text-emerald-400 mx-auto" />
            <button
              onClick={() => handleDownload('csv')}
              className="w-full py-2 bg-emerald-600 hover:bg-emerald-500 text-white text-xs font-semibold rounded-lg transition-colors flex items-center justify-center gap-2"
            >
              <Download className="w-4 h-4" /> Download CSV (.csv)
            </button>
          </div>
        </Card>

        <Card title="JSON Raw Payload Export" subtitle="Full API schema dump for pipelines">
          <div className="space-y-4 text-center py-4">
            <FileCode className="w-12 h-12 text-purple-400 mx-auto" />
            <button
              onClick={() => handleDownload('json')}
              className="w-full py-2 bg-purple-600 hover:bg-purple-500 text-white text-xs font-semibold rounded-lg transition-colors flex items-center justify-center gap-2"
            >
              <Download className="w-4 h-4" /> Download JSON (.json)
            </button>
          </div>
        </Card>
      </div>
    </div>
  );
};

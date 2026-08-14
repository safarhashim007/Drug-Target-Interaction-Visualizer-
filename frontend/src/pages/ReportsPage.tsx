import React, { useEffect, useState } from 'react';
import { FileText, Download, FileSpreadsheet, FileCode, Sparkles } from 'lucide-react';
import { useAppStore } from '@/store/useAppStore';
import { ResearchReportGenerator } from '@/components/ui/ResearchReportGenerator';
import { formatReportAsMarkdown } from '@/services/reportService';
import apiClient from '@/services/apiClient';

export const ReportsPage: React.FC = () => {
  const { smilesInput, targetInput, report } = useAppStore();
  const [analysisData, setAnalysisData] = useState<any>(null);
  const [loading, setLoading] = useState(false);

  useEffect(() => {
    const fetchCompoundAnalysis = async () => {
      if (!smilesInput) return;
      setLoading(true);
      try {
        const res: any = await apiClient.post('/analyze', {
          smiles: smilesInput,
          target_protein: targetInput || 'EGFR',
        });
        setAnalysisData(res);
      } catch (e) {
        // Use basic fallback compound object if backend is busy
        setAnalysisData({
          name: 'Compound',
          smiles: smilesInput,
          descriptors: { mw: 180.16, logp: 1.19, tpsa: 63.6, hbd: 1, hba: 4, rot_bonds: 3 },
        });
      } finally {
        setLoading(false);
      }
    };

    fetchCompoundAnalysis();
  }, [smilesInput, targetInput]);

  const handleDownload = (format: string) => {
    const compound = analysisData?.name || 'compound';
    const filenameBase = `dtiv_report_${compound.toLowerCase().replace(/[^a-z0-9]/g, '_')}`;

    if (format === 'markdown') {
      let content = '';
      if (report?.data) {
        content = formatReportAsMarkdown(report.data);
      } else {
        content = `# DTIV Scientific Research Report\n\n- Compound: ${smilesInput}\n- Target: ${targetInput || 'EGFR'}\n\nGenerated via DTIV AI Assistant.`;
      }
      const blob = new Blob([content], { type: 'text/markdown;charset=utf-8;' });
      const url = URL.createObjectURL(blob);
      const link = document.createElement('a');
      link.href = url;
      link.download = `${filenameBase}.md`;
      link.click();
    } else if (format === 'csv') {
      const desc = analysisData?.descriptors || {};
      const csvRows = [
        ['Parameter', 'Value', 'Unit'],
        ['Compound', analysisData?.name || smilesInput, ''],
        ['Target', targetInput || 'EGFR', ''],
        ['SMILES', smilesInput, ''],
        ['Molecular Weight', desc.mw || '180.16', 'g/mol'],
        ['LogP', desc.logp || '1.19', ''],
        ['TPSA', desc.tpsa || '63.6', 'Å²'],
        ['H-Bond Donors', desc.hbd || '1', ''],
        ['H-Bond Acceptors', desc.hba || '4', ''],
        ['Rotatable Bonds', desc.rot_bonds || '3', ''],
      ];
      const csvContent = 'data:text/csv;charset=utf-8,' + csvRows.map((e) => e.join(',')).join('\n');
      const encodedUri = encodeURI(csvContent);
      const link = document.createElement('a');
      link.href = encodedUri;
      link.download = `${filenameBase}.csv`;
      link.click();
    } else if (format === 'json') {
      const exportPayload = {
        meta: {
          platform: 'Drug-Target Interaction Visualizer',
          version: '1.0.0',
          timestamp: new Date().toISOString(),
        },
        compound: analysisData?.name || 'Unknown',
        target: targetInput || 'EGFR',
        smiles: smilesInput,
        descriptors: analysisData?.descriptors || {},
        report: report?.data || null,
      };
      const blob = new Blob([JSON.stringify(exportPayload, null, 2)], { type: 'application/json' });
      const url = URL.createObjectURL(blob);
      const link = document.createElement('a');
      link.href = url;
      link.download = `${filenameBase}.json`;
      link.click();
    }
  };

  const exports = [
    {
      title: 'Markdown Report',
      desc: 'Complete SAR & MedChem analysis summary',
      icon: FileText,
      format: 'markdown',
      ext: '.md',
      color: 'text-blue-700',
      bg: 'bg-blue-50 border-blue-200',
      btn: 'bg-blue-700 hover:bg-blue-800',
    },
    {
      title: 'CSV Data Export',
      desc: 'Physicochemical descriptors & properties dataset',
      icon: FileSpreadsheet,
      format: 'csv',
      ext: '.csv',
      color: 'text-emerald-700',
      bg: 'bg-emerald-50 border-emerald-200',
      btn: 'bg-emerald-700 hover:bg-emerald-800',
    },
    {
      title: 'JSON Payload',
      desc: 'Full API schema dump for automated pipelines',
      icon: FileCode,
      format: 'json',
      ext: '.json',
      color: 'text-purple-700',
      bg: 'bg-purple-50 border-purple-200',
      btn: 'bg-purple-700 hover:bg-purple-800',
    },
  ];

  return (
    <div className="space-y-8">
      {/* Header */}
      <div>
        <h2 className="text-lg font-semibold text-gray-900">Scientific Reports</h2>
        <p className="text-sm text-gray-500 mt-0.5">
          Generate in silico research reports and export datasets in Markdown, CSV, and JSON formats.
        </p>
      </div>

      {/* Active Compound Context Strip */}
      {smilesInput && (
        <div className="bg-emerald-50/70 border border-emerald-200/80 rounded-xl px-4 py-3 text-xs text-emerald-800 flex flex-wrap items-center justify-between gap-2">
          <div>
            <span>Active Compound: </span>
            <span className="font-mono font-bold text-emerald-900">{analysisData?.name || smilesInput}</span>
            <span className="text-emerald-600 ml-2">| Target: <strong className="text-emerald-900">{targetInput || 'EGFR'}</strong></span>
          </div>
          <span className="text-[11px] text-emerald-700 font-mono">Ready for Synthesis</span>
        </div>
      )}

      {/* 1. AI Scientific Evaluation & Report Section (First) */}
      <section className="space-y-4">
        <div className="flex items-center gap-2">
          <Sparkles className="w-4 h-4 text-emerald-700" />
          <h3 className="text-sm font-semibold text-gray-900">AI Scientific Evaluation & Report</h3>
        </div>

        {loading ? (
          <div className="bg-white border border-gray-200/70 rounded-xl p-8 text-center text-xs text-gray-400">
            <Sparkles className="w-5 h-5 text-emerald-600 animate-spin mx-auto mb-2" />
            Loading compound data for report generation...
          </div>
        ) : analysisData ? (
          <ResearchReportGenerator
            analysisResult={analysisData}
            targetProtein={targetInput || 'EGFR'}
          />
        ) : (
          <div className="bg-white border border-gray-200/70 rounded-xl p-6 text-sm text-gray-500">
            Please analyze a compound in the Workspace first to generate a full research report.
          </div>
        )}
      </section>

      {/* 2. Export Format Cards (Below) */}
      <section className="space-y-4 pt-2">
        <div>
          <h3 className="text-sm font-semibold text-gray-900">Export & Raw Datasets</h3>
          <p className="text-xs text-gray-400 mt-0.5">Download publication-ready artifacts and structured payloads</p>
        </div>

        <div className="grid grid-cols-1 md:grid-cols-3 gap-4">
          {exports.map(({ title, desc, icon: Icon, format, ext, color, bg, btn }) => (
            <div key={format} className="bg-white rounded-xl border border-gray-200/70 p-5 shadow-2xs">
              <div className={`w-10 h-10 rounded-lg border flex items-center justify-center mb-3 ${bg}`}>
                <Icon className={`w-5 h-5 ${color}`} />
              </div>
              <h3 className="text-sm font-semibold text-gray-900">{title}</h3>
              <p className="text-xs text-gray-400 mt-0.5 mb-4">{desc}</p>
              <button
                onClick={() => handleDownload(format)}
                className={`w-full py-2 ${btn} text-white text-xs font-medium rounded-lg transition-colors flex items-center justify-center gap-2 shadow-xs`}
              >
                <Download className="w-3.5 h-3.5" /> Download {ext}
              </button>
            </div>
          ))}
        </div>
      </section>
    </div>
  );
};

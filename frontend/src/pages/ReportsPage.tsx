import React, { useEffect, useState } from 'react';
import { FileText, Download, FileSpreadsheet, FileCode, Sparkles, RefreshCw } from 'lucide-react';
import { useAppStore } from '@/store/useAppStore';
import { ResearchReportGenerator } from '@/components/ui/ResearchReportGenerator';
import { formatReportAsMarkdown } from '@/services/reportService';
import apiClient from '@/services/apiClient';

export const ReportsPage: React.FC = () => {
  const { smilesInput, targetInput, report, setReport, setSmilesInput, selectedReportType } = useAppStore();
  const [customSmiles, setCustomSmiles] = useState(smilesInput || '');
  const [analysisData, setAnalysisData] = useState<any>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState('');

  const fetchCompoundAnalysis = async (query?: string) => {
    const input = query !== undefined ? query : (customSmiles || smilesInput);
    if (!input.trim()) return;
    setLoading(true);
    setError('');
    setAnalysisData(null);
    setReport({ status: 'idle', data: null, error: null });
    try {
      const res: any = await apiClient.post('/analyze', {
        smiles: input.trim(),
        target_protein: targetInput || 'COX2',
      });
      setAnalysisData(res);
      if (res?.smiles) {
        setSmilesInput(res.smiles);
      }
    } catch (e) {
      setError('Analysis failed. Check the backend connection and retry; no report data was generated.');
    } finally {
      setLoading(false);
    }
  };

  useEffect(() => {
    if (smilesInput) {
      setCustomSmiles(smilesInput);
      fetchCompoundAnalysis(smilesInput);
    }
  }, [smilesInput, targetInput]);

  const handleSubmit = (e: React.FormEvent) => {
    e.preventDefault();
    if (customSmiles.trim()) {
      fetchCompoundAnalysis(customSmiles.trim());
    }
  };

  const handleDownload = (format: string) => {
    if (!analysisData || loading) return;
    const compound = analysisData?.name || 'compound';
    const filenameBase = `molevia_report_${compound.toLowerCase().replace(/[^a-z0-9]/g, '_')}`;

    if (format === 'markdown') {
      let content = '';
      if (report?.data) {
        content = formatReportAsMarkdown(report.data, selectedReportType);
      } else {
        content = `# Molevia AI Scientific Research Report\n\n- Compound: ${customSmiles || smilesInput}\n- Target: ${targetInput || 'COX2'}\n\nGenerated via Molevia AI Assistant.`;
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
        ['Compound', analysisData?.name || customSmiles || smilesInput, ''],
        ['Target', targetInput || 'COX2', ''],
        ['SMILES', customSmiles || smilesInput, ''],
        ['Molecular Weight', desc.mw ?? 'Not supplied', 'g/mol'],
        ['LogP', desc.logp ?? 'Not supplied', ''],
        ['TPSA', desc.tpsa ?? 'Not supplied', 'Å²'],
        ['H-Bond Donors', desc.hbd ?? 'Not supplied', ''],
        ['H-Bond Acceptors', desc.hba ?? 'Not supplied', ''],
        ['Rotatable Bonds', desc.rot_bonds ?? 'Not supplied', ''],
      ];
      const csvContent = 'data:text/csv;charset=utf-8,' + csvRows.map(row => row.map(value => '"' + String(value ?? '').replace(/"/g, '""') + '"').join(',')).join('\n');
      const encodedUri = encodeURI(csvContent);
      const link = document.createElement('a');
      link.href = encodedUri;
      link.download = `${filenameBase}.csv`;
      link.click();
    } else if (format === 'json') {
      const exportPayload = {
        meta: {
          platform: 'Molevia AI',
          version: '1.0.0',
          timestamp: new Date().toISOString(),
        },
        compound: analysisData?.name || 'Unknown',
        target: targetInput || 'COX2',
        smiles: customSmiles || smilesInput,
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
      desc: 'Complete SAR & Medicinal Chemistry research analysis summary',
      icon: FileText,
      format: 'markdown',
      ext: '.md',
      color: 'text-emerald-700',
      bg: 'bg-emerald-50 border-emerald-200/70',
    },
    {
      title: 'CSV Data Export',
      desc: 'Physicochemical descriptors & property matrices dataset',
      icon: FileSpreadsheet,
      format: 'csv',
      ext: '.csv',
      color: 'text-teal-700',
      bg: 'bg-teal-50 border-teal-200/70',
    },
    {
      title: 'JSON Payload',
      desc: 'Full computational schema dump for automated analysis pipelines',
      icon: FileCode,
      format: 'json',
      ext: '.json',
      color: 'text-purple-700',
      bg: 'bg-purple-50 border-purple-200/70',
    },
  ];

  return (
    <div className="space-y-6 pb-12">
      {/* 1. Header & Search Input */}
      <div className="glass-panel p-5 space-y-4">
        <div className="flex items-center gap-2">
          <FileText className="w-4 h-4 text-emerald-600" />
          <h2 className="text-base font-bold text-gray-900">Research reports & dossiers</h2>
        </div>
        <p className="text-xs text-gray-500">
          Create transparent computational records and export structured research data.
        </p>

        <form onSubmit={handleSubmit} className="flex gap-2 pt-2 border-t border-gray-100">
          <input
            type="text"
            value={customSmiles}
            onChange={(e) => setCustomSmiles(e.target.value)}
            placeholder="Enter compound name or SMILES..."
            className="flex-1 bg-white/80 border border-gray-200/90 rounded-xl px-3.5 py-2 text-xs text-gray-900 placeholder-gray-400 focus:outline-none focus:bg-white focus:border-emerald-500 font-sans shadow-2xs"
          />
          <button
            type="submit"
            disabled={loading || !customSmiles.trim()}
            className="px-5 py-2 bg-gradient-to-r from-emerald-600 to-teal-600 hover:from-emerald-700 hover:to-teal-700 disabled:opacity-50 text-white text-xs font-semibold rounded-xl shadow-sm transition-all"
          >
            {loading ? 'Preparing…' : 'Generate Report'}
          </button>
        </form>
      </div>

      {error && <p role="alert" className="text-red-700">{error}</p>}
      {/* 2. AI Scientific Report Section */}
      <div className="space-y-3">
        {loading ? (
          <div className="glass-panel p-10 text-center text-xs text-gray-400 space-y-2">
            <Sparkles className="w-5 h-5 text-emerald-600 animate-spin mx-auto" />
            <p className="font-medium text-gray-700">Synthesizing comprehensive research dossier…</p>
          </div>
        ) : analysisData ? (
          <ResearchReportGenerator
            analysisResult={analysisData}
            targetProtein={targetInput || 'COX2'}
          />
        ) : (
          <div className="glass-panel p-6 text-xs text-gray-500">
            Please enter a compound or run an analysis in the Workspace first to generate a full report.
          </div>
        )}
      </div>

      {/* 3. Export Format Cards */}
      <div className="space-y-3">
        <h3 className="text-sm font-bold text-gray-900">Export Research Datasets</h3>
        <div className="grid grid-cols-1 md:grid-cols-3 gap-4">
          {exports.map(({ title, desc, icon: Icon, format, ext, color, bg }) => (
            <div key={format} className="glass-panel p-5 flex flex-col justify-between space-y-4 hover:border-emerald-300 transition-all">
              <div>
                <div className={`w-10 h-10 rounded-xl border flex items-center justify-center mb-3 shadow-2xs ${bg}`}>
                  <Icon className={`w-5 h-5 ${color}`} />
                </div>
                <h4 className="text-sm font-bold text-gray-900">{title}</h4>
                <p className="text-xs text-gray-500 mt-1 leading-relaxed">{desc}</p>
              </div>
              <button
                disabled={!analysisData || loading}
                onClick={() => handleDownload(format)}
                className="w-full py-2.5 bg-gradient-to-r from-emerald-600 to-teal-600 hover:from-emerald-700 hover:to-teal-700 text-white text-xs font-semibold rounded-xl transition-all flex items-center justify-center gap-2 shadow-sm active:scale-[0.98]"
              >
                <Download className="w-3.5 h-3.5" /> Download {ext}
              </button>
            </div>
          ))}
        </div>
      </div>
    </div>
  );
};

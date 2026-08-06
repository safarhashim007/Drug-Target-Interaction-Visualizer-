import React, { useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { AnalysisProgressPanel, AnalysisStage, AnalysisStatus } from './AnalysisProgressPanel';
import { Search, Target, Play, CheckCircle2, ArrowRight } from 'lucide-react';
import apiClient from '@/services/apiClient';

const TARGET_PRESETS = ['EGFR', 'TP53', 'DRD2', 'HER2', 'ACE2', 'BRAF', 'COX2'];

export const HeroSearchWorkflow: React.FC = () => {
  const { smilesInput, setSmilesInput, targetInput, setTargetInput } = useAppStore();

  const [status, setStatus] = useState<AnalysisStatus>('idle');
  const [stages, setStages] = useState<AnalysisStage[]>([
    { id: '1', label: 'Fetching compound structure', completed: false, active: false },
    { id: '2', label: 'Computing physicochemical descriptors', completed: false, active: false },
    { id: '3', label: 'Predicting target affinity', completed: false, active: false },
    { id: '4', label: 'Running ADMET risk models', completed: false, active: false },
    { id: '5', label: 'Rendering structural results', completed: false, active: false },
  ]);
  const [elapsed, setElapsed] = useState(0);
  const [resultsCount, setResultsCount] = useState(0);
  const [errorMessage, setErrorMessage] = useState('');

  const executeAnalysis = async () => {
    if (!smilesInput.trim()) return;

    setStatus('pressed');
    setTimeout(() => setStatus('running'), 150);

    setErrorMessage('');
    const startTime = performance.now();

    // Reset stages
    setStages((prev) => prev.map((s) => ({ ...s, completed: false, active: false })));

    try {
      // Stage 1
      setStages((prev) =>
        prev.map((s, idx) => ({ ...s, active: idx === 0, completed: idx < 0 }))
      );

      // Stage 2
      await new Promise((r) => setTimeout(r, 200));
      setStages((prev) =>
        prev.map((s, idx) => ({ ...s, active: idx === 1, completed: idx < 1 }))
      );

      // Call Backend API via Axios apiClient
      const result: any = await apiClient.post('/analyze', {
        smiles: smilesInput,
        target_protein: targetInput,
      });

      // Stage 3
      await new Promise((r) => setTimeout(r, 200));
      setStages((prev) =>
        prev.map((s, idx) => ({ ...s, active: idx === 2, completed: idx < 2 }))
      );

      // Stage 4
      await new Promise((r) => setTimeout(r, 200));
      setStages((prev) =>
        prev.map((s, idx) => ({ ...s, active: idx === 3, completed: idx < 3 }))
      );

      // Stage 5
      await new Promise((r) => setTimeout(r, 200));
      setStages((prev) =>
        prev.map((s, idx) => ({ ...s, active: idx === 4, completed: idx < 4 }))
      );

      const totalElapsed = (performance.now() - startTime) / 1000;
      setElapsed(totalElapsed);
      setResultsCount(result?.descriptors ? Object.keys(result.descriptors).length : 48);

      setStages((prev) => prev.map((s) => ({ ...s, completed: true, active: false })));
      setStatus('success');
    } catch (err: any) {
      setErrorMessage(err?.response?.data?.error || err?.message || 'Failed to complete analysis pipeline.');
      setStatus('error');
    }
  };

  return (
    <div className="bg-[#0f1422] border border-white/10 rounded-2xl p-6 shadow-sm space-y-6">
      {/* Workflow Stepper Bar */}
      <div className="flex items-center justify-between border-b border-white/10 pb-4">
        <div className="flex items-center gap-2 text-xs font-semibold text-gray-300">
          <span className="w-5 h-5 rounded-full bg-blue-600/20 border border-blue-500/30 text-blue-400 flex items-center justify-center text-[10px]">
            1
          </span>
          <span>Search Compound</span>
        </div>
        <ArrowRight className="w-3.5 h-3.5 text-gray-400" />
        <div className="flex items-center gap-2 text-xs font-semibold text-gray-300">
          <span className="w-5 h-5 rounded-full bg-blue-600/20 border border-blue-500/30 text-blue-400 flex items-center justify-center text-[10px]">
            2
          </span>
          <span>Select Target</span>
        </div>
        <ArrowRight className="w-3.5 h-3.5 text-gray-400" />
        <div className="flex items-center gap-2 text-xs font-semibold text-gray-300">
          <span className="w-5 h-5 rounded-full bg-blue-600/20 border border-blue-500/30 text-blue-400 flex items-center justify-center text-[10px]">
            3
          </span>
          <span>Analyze Pipeline</span>
        </div>
        <ArrowRight className="w-3.5 h-3.5 text-gray-400" />
        <div className="flex items-center gap-2 text-xs font-semibold text-gray-300">
          <span className="w-5 h-5 rounded-full bg-blue-600/20 border border-blue-500/30 text-blue-400 flex items-center justify-center text-[10px]">
            4
          </span>
          <span>Review Results</span>
        </div>
      </div>

      {/* Primary Input Controls */}
      <div className="grid grid-cols-1 md:grid-cols-12 gap-4 items-center">
        {/* Compound Search Input */}
        <div className="md:col-span-6 space-y-1.5">
          <label className="text-xs font-medium text-gray-300 flex items-center gap-1.5">
            <Search className="w-3.5 h-3.5 text-blue-400" />
            <span>Compound SMILES or Common Name</span>
          </label>
          <input
            type="text"
            value={smilesInput}
            onChange={(e) => setSmilesInput(e.target.value)}
            placeholder="e.g. Aspirin, CC(=O)OC1=CC=CC=C1C(=O)O"
            className="w-full bg-[#141b2d] border border-white/10 rounded-xl px-3.5 py-2.5 text-xs text-white placeholder-gray-400 focus:outline-none focus:border-blue-500 focus:ring-1 focus:ring-blue-500 transition-all font-mono"
          />
        </div>

        {/* Target Selector */}
        <div className="md:col-span-4 space-y-1.5">
          <label className="text-xs font-medium text-gray-300 flex items-center gap-1.5">
            <Target className="w-3.5 h-3.5 text-indigo-400" />
            <span>Target Protein Symbol</span>
          </label>
          <div className="flex gap-2">
            <input
              type="text"
              value={targetInput}
              onChange={(e) => setTargetInput(e.target.value.toUpperCase())}
              placeholder="e.g. EGFR"
              className="w-full bg-[#141b2d] border border-white/10 rounded-xl px-3.5 py-2.5 text-xs text-white placeholder-gray-400 focus:outline-none focus:border-indigo-500 focus:ring-1 focus:ring-indigo-500 transition-all font-mono uppercase"
            />
          </div>
        </div>

        {/* Action Button */}
        <div className="md:col-span-2 flex items-end pt-5">
          <button
            onClick={executeAnalysis}
            disabled={status === 'running' || !smilesInput.trim()}
            className={`w-full py-2.5 px-4 rounded-xl text-xs font-semibold flex items-center justify-center gap-2 transition-all duration-150 active:scale-[0.98] ${
              status === 'running'
                ? 'bg-blue-600/50 text-white opacity-70 cursor-not-allowed'
                : status === 'success'
                ? 'bg-emerald-600 hover:bg-emerald-500 text-white shadow-sm shadow-emerald-500/20'
                : 'bg-blue-600 hover:bg-blue-500 text-white shadow-sm shadow-blue-500/20'
            }`}
          >
            {status === 'running' ? (
              <span>Analyzing…</span>
            ) : status === 'success' ? (
              <>
                <CheckCircle2 className="w-4 h-4" />
                <span>Re-Analyze</span>
              </>
            ) : (
              <>
                <Play className="w-4 h-4 fill-current" />
                <span>Analyze</span>
              </>
            )}
          </button>
        </div>
      </div>

      {/* Quick Target Preset Chips */}
      <div className="flex items-center gap-2 text-xs pt-1">
        <span className="text-gray-400 text-[11px] font-medium">Quick Target Presets:</span>
        <div className="flex flex-wrap gap-1.5">
          {TARGET_PRESETS.map((t) => (
            <button
              key={t}
              onClick={() => setTargetInput(t)}
              className={`px-2 py-0.5 rounded-md text-[10px] font-mono transition-colors ${
                targetInput === t
                  ? 'bg-indigo-600/30 border border-indigo-500/50 text-indigo-300 font-bold'
                  : 'bg-white/[0.04] hover:bg-white/[0.08] text-gray-400 border border-white/5'
              }`}
            >
              {t}
            </button>
          ))}
        </div>
      </div>

      {/* Progress & Feedback State Machine Panel */}
      <AnalysisProgressPanel
        status={status}
        stages={stages}
        elapsedSeconds={elapsed}
        resultsCount={resultsCount}
        errorMessage={errorMessage}
        onRetry={executeAnalysis}
      />
    </div>
  );
};

import React, { useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { AnalysisProgressPanel, AnalysisStage, AnalysisStatus } from './AnalysisProgressPanel';
import { FlaskConical, Play, CheckCircle2, Search } from 'lucide-react';
import apiClient from '@/services/apiClient';

const TARGET_PRESETS = ['EGFR', 'TP53', 'DRD2', 'HER2', 'ACE2', 'BRAF', 'COX2'];

interface HeroSearchWorkflowProps {
  onAnalysisStart?: () => void;
  onAnalysisSuccess?: (result: any) => void;
  onAnalysisError?: (error: string) => void;
}

export const HeroSearchWorkflow: React.FC<HeroSearchWorkflowProps> = ({
  onAnalysisStart,
  onAnalysisSuccess,
  onAnalysisError,
}) => {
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

    if (onAnalysisStart) onAnalysisStart();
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
      if (result?.smiles) {
        setSmilesInput(result.smiles);
      }
      if (onAnalysisSuccess) {
        onAnalysisSuccess(result);
      }
    } catch (err: any) {
      let cleanMsg = err?.response?.data?.error || err?.message || 'Failed to complete analysis pipeline.';
      if (cleanMsg.includes('Request failed with status code 400') || cleanMsg === 'Request failed with status code 400') {
        cleanMsg = "We couldn't analyze this compound with the selected target. Please enter a valid compound name or SMILES.";
      }
      setErrorMessage(cleanMsg);
      setStatus('error');
      if (onAnalysisError) {
        onAnalysisError(cleanMsg);
      }
    }
  };

  return (
    <div className="workspace-panel p-6 space-y-5">
      {/* Title */}
      <div className="flex items-center gap-2">
        <FlaskConical className="w-4 h-4 text-emerald-600 stroke-[1.5]" />
        <h2 className="text-sm font-semibold text-gray-900">Molecular Analysis Workspace</h2>
      </div>

      {/* Primary Input Controls */}
      <div className="grid grid-cols-1 md:grid-cols-12 gap-3 items-end">
        {/* Compound Input */}
        <div className="md:col-span-6 space-y-1.5">
          <label className="text-[10px] font-semibold text-gray-400 uppercase tracking-widest">
            Compound
          </label>
          <input
            type="text"
            value={smilesInput}
            onChange={(e) => setSmilesInput(e.target.value)}
            placeholder="Name, SMILES, or identifier (e.g. Aspirin)"
            className="w-full bg-gray-50/80 border border-[rgba(0,0,0,0.08)] rounded-lg px-3.5 py-2.5 text-sm text-gray-900 placeholder-gray-400 focus:outline-none focus:bg-white focus:border-emerald-500 focus:ring-1 focus:ring-emerald-500/20 transition-all font-mono"
          />
        </div>

        {/* Target Selector */}
        <div className="md:col-span-4 space-y-1.5">
          <label className="text-[10px] font-semibold text-gray-400 uppercase tracking-widest">
            Target Protein
          </label>
          <input
            type="text"
            value={targetInput}
            onChange={(e) => setTargetInput(e.target.value.toUpperCase())}
            placeholder="e.g. EGFR"
            className="w-full bg-gray-50/80 border border-[rgba(0,0,0,0.08)] rounded-lg px-3.5 py-2.5 text-sm text-gray-900 placeholder-gray-400 focus:outline-none focus:bg-white focus:border-emerald-500 focus:ring-1 focus:ring-emerald-500/20 transition-all font-mono uppercase"
          />
        </div>

        {/* Analyze Button */}
        <div className="md:col-span-2">
          <button
            onClick={executeAnalysis}
            disabled={status === 'running' || !smilesInput.trim()}
            className={`w-full py-2.5 px-3 rounded-lg text-sm font-medium flex items-center justify-center gap-1.5 transition-all duration-150 ${
              status === 'running'
                ? 'bg-emerald-600/60 text-white cursor-not-allowed'
                : 'bg-emerald-600 hover:bg-emerald-700 text-white shadow-sm'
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
                <Play className="w-4 h-4" />
                <span>Analyze</span>
              </>
            )}
          </button>
        </div>
      </div>

      {/* Quick Target Preset Chips */}
      <div className="flex items-center gap-2">
        <span className="text-[10px] text-gray-400 font-medium">Targets:</span>
        <div className="flex flex-wrap gap-1.5">
          {TARGET_PRESETS.map((t) => (
            <button
              key={t}
              onClick={() => setTargetInput(t)}
              className={`px-2.5 py-0.5 rounded-md text-xs font-mono transition-colors ${
                targetInput === t
                  ? 'bg-emerald-50 border border-emerald-200 text-emerald-800 font-semibold'
                  : 'bg-gray-50 hover:bg-gray-100 text-gray-500 border border-gray-200'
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

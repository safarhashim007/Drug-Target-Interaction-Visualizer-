import React, { useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { AnalysisProgressPanel, AnalysisStage, AnalysisStatus } from './AnalysisProgressPanel';
import { FlaskConical, Play, CheckCircle2, Search } from 'lucide-react';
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
    <div className="bg-white border border-gray-200 rounded-xl p-5 shadow-xs space-y-5">
      {/* Title */}
      <div className="flex items-center gap-2">
        <FlaskConical className="w-4.5 h-4.5 text-emerald-700 stroke-[1.75]" />
        <h2 className="text-sm font-bold text-gray-900 tracking-tight">Molecular Analysis Workspace</h2>
      </div>

      {/* Primary Input Controls */}
      <div className="grid grid-cols-1 md:grid-cols-12 gap-3 items-end">
        {/* Compound Search Input */}
        <div className="md:col-span-6 space-y-1">
          <label className="text-[11px] font-semibold text-gray-500 uppercase tracking-wider">
            Compound (SMILES or Name)
          </label>
          <div className="relative">
            <input
              type="text"
              value={smilesInput}
              onChange={(e) => setSmilesInput(e.target.value)}
              placeholder="e.g. Aspirin, CC(=O)OC1=CC=CC=C1C(=O)O"
              className="w-full bg-[#f3f4f6] border border-gray-200 rounded-lg px-3 py-2 text-xs text-gray-900 placeholder-gray-400 focus:outline-none focus:bg-white focus:border-emerald-600 focus:ring-1 focus:ring-emerald-600/30 transition-all font-mono"
            />
          </div>
        </div>

        {/* Target Selector */}
        <div className="md:col-span-4 space-y-1">
          <label className="text-[11px] font-semibold text-gray-500 uppercase tracking-wider">
            Target Protein
          </label>
          <input
            type="text"
            value={targetInput}
            onChange={(e) => setTargetInput(e.target.value.toUpperCase())}
            placeholder="e.g. EGFR"
            className="w-full bg-[#f3f4f6] border border-gray-200 rounded-lg px-3 py-2 text-xs text-gray-900 placeholder-gray-400 focus:outline-none focus:bg-white focus:border-emerald-600 focus:ring-1 focus:ring-emerald-600/30 transition-all font-mono uppercase"
          />
        </div>

        {/* Action Button */}
        <div className="md:col-span-2">
          <button
            onClick={executeAnalysis}
            disabled={status === 'running' || !smilesInput.trim()}
            className={`w-full py-2 px-3 rounded-lg text-xs font-semibold flex items-center justify-center gap-1.5 transition-all duration-150 active:scale-[0.98] ${
              status === 'running'
                ? 'bg-emerald-700/60 text-white cursor-not-allowed'
                : status === 'success'
                ? 'bg-[#047857] hover:bg-[#046c4e] text-white shadow-xs'
                : 'bg-[#047857] hover:bg-[#046c4e] text-white shadow-xs'
            }`}
          >
            {status === 'running' ? (
              <span>Analyzing…</span>
            ) : status === 'success' ? (
              <>
                <CheckCircle2 className="w-3.5 h-3.5" />
                <span>Re-Analyze</span>
              </>
            ) : (
              <>
                <Search className="w-3.5 h-3.5" />
                <span>Search</span>
              </>
            )}
          </button>
        </div>
      </div>

      {/* Quick Target Preset Chips */}
      <div className="flex items-center gap-2 text-xs">
        <span className="text-[10px] text-gray-400 font-semibold uppercase tracking-wider">Presets:</span>
        <div className="flex flex-wrap gap-1">
          {TARGET_PRESETS.map((t) => (
            <button
              key={t}
              onClick={() => setTargetInput(t)}
              className={`px-2 py-0.5 rounded-md text-[10px] font-mono transition-colors ${
                targetInput === t
                  ? 'bg-emerald-100 border border-emerald-300 text-emerald-800 font-bold'
                  : 'bg-gray-100 hover:bg-gray-200 text-gray-600 border border-gray-200'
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

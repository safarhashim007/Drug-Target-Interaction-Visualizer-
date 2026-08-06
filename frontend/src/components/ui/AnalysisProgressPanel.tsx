import React from 'react';
import { CheckCircle2, AlertCircle, RefreshCw, Loader2 } from 'lucide-react';

export interface AnalysisStage {
  id: string;
  label: string;
  completed: boolean;
  active: boolean;
}

export type AnalysisStatus = 'idle' | 'pressed' | 'running' | 'success' | 'error';

interface AnalysisProgressPanelProps {
  status: AnalysisStatus;
  stages: AnalysisStage[];
  elapsedSeconds?: number;
  resultsCount?: number;
  errorMessage?: string;
  onRetry?: () => void;
}

export const AnalysisProgressPanel: React.FC<AnalysisProgressPanelProps> = ({
  status,
  stages,
  elapsedSeconds = 0,
  resultsCount = 0,
  errorMessage,
  onRetry,
}) => {
  if (status === 'idle' || status === 'pressed') {
    return null;
  }

  if (status === 'running') {
    return (
      <div className="bg-emerald-50/70 border border-emerald-200 rounded-xl p-4 shadow-2xs space-y-3 transition-all duration-200 animate-in fade-in">
        <div className="flex items-center justify-between">
          <div className="flex items-center gap-2">
            <Loader2 className="w-4 h-4 text-emerald-700 animate-spin" />
            <span className="text-xs font-bold text-emerald-900 uppercase tracking-wide">
              Analyzing Pipeline in Progress…
            </span>
          </div>
          <span className="text-[11px] font-mono text-emerald-700">{elapsedSeconds.toFixed(1)}s</span>
        </div>

        <div className="space-y-2">
          {stages.map((stage) => (
            <div key={stage.id} className="flex items-center gap-2.5 text-xs">
              {stage.completed ? (
                <span className="w-2 h-2 rounded-full bg-emerald-600 flex-shrink-0" />
              ) : stage.active ? (
                <span className="w-2 h-2 rounded-full bg-emerald-500 animate-ping flex-shrink-0" />
              ) : (
                <span className="w-2 h-2 rounded-full border border-gray-300 flex-shrink-0" />
              )}
              <span
                className={`font-medium ${
                  stage.completed
                    ? 'text-emerald-900'
                    : stage.active
                    ? 'text-emerald-700 font-bold'
                    : 'text-gray-400'
                }`}
              >
                {stage.label}
              </span>
            </div>
          ))}
        </div>
      </div>
    );
  }

  if (status === 'success') {
    return (
      <div className="bg-emerald-50 border border-emerald-200 rounded-xl p-4 shadow-2xs flex items-center justify-between animate-in fade-in duration-200">
        <div className="flex items-center gap-3">
          <CheckCircle2 className="w-5 h-5 text-emerald-700 flex-shrink-0" />
          <div>
            <p className="text-xs font-bold text-emerald-900">✓ Analysis completed</p>
            <p className="text-[11px] text-emerald-700 font-mono">
              Duration: {elapsedSeconds.toFixed(1)}s • {resultsCount} predicted targets / descriptors updated
            </p>
          </div>
        </div>
      </div>
    );
  }

  if (status === 'error') {
    return (
      <div className="bg-red-50 border border-red-200 rounded-xl p-4 flex items-center justify-between animate-in fade-in duration-200">
        <div className="flex items-center gap-3">
          <AlertCircle className="w-5 h-5 text-red-600 flex-shrink-0" />
          <div>
            <p className="text-xs font-bold text-red-900">Analysis Failed</p>
            <p className="text-[11px] text-red-700">{errorMessage || 'An error occurred during computational processing.'}</p>
          </div>
        </div>
        {onRetry && (
          <button
            onClick={onRetry}
            className="flex items-center gap-1.5 px-3 py-1.5 bg-red-100 hover:bg-red-200 border border-red-300 text-red-800 rounded-lg text-xs font-medium transition-all"
          >
            <RefreshCw className="w-3.5 h-3.5" />
            Retry
          </button>
        )}
      </div>
    );
  }

  return null;
};

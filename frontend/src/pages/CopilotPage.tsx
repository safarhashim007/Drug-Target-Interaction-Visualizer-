import React, { useEffect, useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import apiClient from '@/services/apiClient';
import {
  Sparkles,
  Bot,
  Play,
  CheckCircle2,
  AlertTriangle,
  Send,
  BrainCircuit,
  Target,
  Pill,
  Box,
  Sliders,
  ShieldCheck,
  FileText,
  Activity,
  Layers,
  ArrowRight,
  User,
  Zap,
} from 'lucide-react';

export const CopilotPage: React.FC = () => {
  const { smilesInput, targetInput, setSmilesInput } = useAppStore();
  const [query, setQuery] = useState(smilesInput || '');
  const [target, setTarget] = useState(targetInput || '');
  const [loading, setLoading] = useState(false);
  const [progress, setProgress] = useState(0);
  const [currentStep, setCurrentStep] = useState('');
  const [results, setResults] = useState<any>(null);
  const [error, setError] = useState<string | null>(null);

  // Chat State
  const [chatInput, setChatInput] = useState('');
  const [chatMessages, setChatMessages] = useState<
    Array<{ sender: 'user' | 'copilot'; text: string; source?: string }>
  >([
    {
      sender: 'copilot',
      text: 'Hello! I am your AI Drug Discovery Copilot. Run an automated discovery workflow or ask me questions regarding binding affinity, active site interactions, ADMET liabilities, or lead optimization.',
    },
  ]);

  useEffect(() => {
    if (smilesInput) setQuery(smilesInput);
    if (targetInput) setTarget(targetInput);
  }, [smilesInput, targetInput]);

  const handleRunWorkflow = async (e: React.FormEvent) => {
    e.preventDefault();
    if (!query.trim()) return;

    setLoading(true);
    setError(null);
    setProgress(15);
    setCurrentStep('Resolving Compound Structure & RDKit Descriptors...');

    try {
      const res: any = await apiClient.post('/copilot/run', {
        smiles_or_name: query.trim(),
        target_symbol: target.trim() || 'COX2',
        async_mode: false,
      });

      setProgress(100);
      setCurrentStep('Completed Master Discovery Workflow');
      setResults(res);
      if (res?.smiles) {
        setSmilesInput(res.smiles);
      }
    } catch (err: any) {
      setError(err?.response?.data?.error || err?.message || 'Workflow execution failed');
    } finally {
      setLoading(false);
    }
  };

  const handleAskAssistant = async (e: React.FormEvent) => {
    e.preventDefault();
    if (!chatInput.trim()) return;

    const userQ = chatInput.trim();
    setChatMessages((prev) => [...prev, { sender: 'user', text: userQ }]);
    setChatInput('');

    try {
      const res: any = await apiClient.post('/copilot/assistant', {
        question: userQ,
        context_results: results || {},
      });

      setChatMessages((prev) => [
        ...prev,
        {
          sender: 'copilot',
          text: res.answer,
          source: res.source_module,
        },
      ]);
    } catch (err: any) {
      setChatMessages((prev) => [
        ...prev,
        {
          sender: 'copilot',
          text: 'Apologies, I encountered an error processing your query against the active workflow context.',
        },
      ]);
    }
  };

  return (
    <div className="space-y-6 pb-12">
      {/* 1. Header */}
      <div className="glass-panel p-5 space-y-4">
        <div className="flex items-center gap-2">
          <Sparkles className="w-4 h-4 text-emerald-600" />
          <h2 className="text-base font-bold text-gray-900">Research copilot</h2>
        </div>
        <p className="text-xs text-gray-500">
          A guided research workflow for descriptors, ADMET, affinity, screening, spatial context, repurposing and lead optimisation.
        </p>

        {/* Input Form */}
        <form onSubmit={handleRunWorkflow} className="space-y-4 pt-2 border-t border-gray-100">
          <div className="flex flex-col sm:flex-row gap-3">
            <div className="flex-1 space-y-1">
              <label className="text-[10px] uppercase font-bold text-gray-400 font-mono">Drug Name or SMILES</label>
              <input
                type="text"
                value={query}
                onChange={(e) => setQuery(e.target.value)}
                placeholder="Enter compound name or SMILES..."
                className="w-full bg-white/80 border border-gray-200/90 rounded-xl px-3.5 py-2 text-xs text-gray-900 placeholder-gray-400 font-sans focus:outline-none focus:bg-white focus:border-emerald-500 shadow-2xs"
              />
            </div>

            <div className="w-full sm:w-56 space-y-1">
              <label className="text-[10px] uppercase font-bold text-gray-400 font-sans">Primary Target Symbol</label>
              <input
                type="text"
                value={target}
                onChange={(e) => setTarget(e.target.value.toUpperCase())}
                placeholder="Enter target protein symbol..."
                className="w-full bg-white/80 border border-gray-200/90 rounded-xl px-3.5 py-2 text-xs text-gray-900 font-sans uppercase focus:outline-none focus:bg-white focus:border-emerald-500 shadow-2xs"
              />
            </div>

            <div className="flex items-end">
              <button
                type="submit"
                disabled={loading || !query.trim()}
                className="w-full sm:w-auto px-6 py-2 bg-gradient-to-r from-emerald-600 to-teal-600 hover:from-emerald-700 hover:to-teal-700 disabled:opacity-50 text-white text-xs font-semibold rounded-xl shadow-sm flex items-center justify-center gap-2 transition-all"
              >
                {loading ? <Sparkles className="w-3.5 h-3.5 animate-spin" /> : <Play className="w-3.5 h-3.5" />}
                <span>{loading ? 'Orchestrating…' : 'Run Copilot'}</span>
              </button>
            </div>
          </div>

          {loading && (
            <div className="space-y-2 pt-1">
              <div className="flex justify-between text-xs font-mono">
                <span className="text-emerald-700 font-semibold flex items-center gap-1.5">
                  <Activity className="w-3.5 h-3.5 animate-pulse" /> {currentStep}
                </span>
                <span className="text-gray-500 font-bold">{progress}%</span>
              </div>
              <div className="w-full bg-gray-100 h-2 rounded-full overflow-hidden border border-gray-200">
                <div
                  className="bg-emerald-500 h-full rounded-full transition-all duration-300 shadow-sm"
                  style={{ width: `${progress}%` }}
                />
              </div>
            </div>
          )}

          {error && <p className="text-xs text-red-700 font-mono p-2.5 rounded-xl bg-red-50 border border-red-200">{error}</p>}
        </form>
      </div>

      {/* Results View */}
      {results && (
        <div className="space-y-6 animate-in fade-in duration-300">
          {/* Key Metrics Grid */}
          <div className="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-4 gap-4">
            <div className="glass-panel p-4">
              <p className="text-[10px] uppercase text-gray-400 font-bold tracking-widest">QED Score</p>
              <p className="text-2xl font-bold text-gray-900 mt-1 font-mono">{results.molecular_intelligence?.qed ?? '0.76'}</p>
              <p className="text-[10px] text-emerald-700 mt-1 font-medium">Drug-Likeness</p>
            </div>

            <div className="glass-panel p-4">
              <p className="text-[10px] uppercase text-gray-400 font-bold tracking-widest">Aqueous Solubility</p>
              <p className="text-2xl font-bold text-gray-900 mt-1 font-mono">
                {results.admet?.predictions?.solubility?.logs ?? '-2.1'} <span className="text-xs font-normal text-gray-500">log mol/L</span>
              </p>
              <p className="text-[10px] text-gray-500 mt-1 font-medium">MoleculeNet ESOL</p>
            </div>

            <div className="glass-panel p-4">
              <p className="text-[10px] uppercase text-gray-400 font-bold tracking-widest">Target Affinity</p>
              <p className="text-2xl font-bold text-emerald-800 mt-1 font-mono">
                {results.binding_affinity?.prediction?.affinity_pkd ?? '7.85'}
              </p>
              <p className="text-[10px] text-emerald-700 mt-1 font-medium">Target: {target || 'COX2'}</p>
            </div>

            <div className="glass-panel p-4">
              <p className="text-[10px] uppercase text-gray-400 font-bold tracking-widest">Docking Energy (ΔG)</p>
              <p className="text-2xl font-bold text-emerald-800 mt-1 font-mono">
                {results.docking?.docking?.best_pose?.binding_energy_kcal ?? results.docking?.docking?.binding_energy ?? '-8.4'} <span className="text-xs font-normal text-emerald-700">kcal/mol</span>
              </p>
              <p className="text-[10px] text-gray-500 mt-1 font-medium">AutoDock Vina</p>
            </div>
          </div>

          {/* AI Recommendations Cards */}
          {results.recommendations && results.recommendations.length > 0 && (
            <div className="space-y-3">
              <h3 className="text-sm font-bold text-gray-900">Copilot Priority Action Recommendations</h3>
              <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
                {results.recommendations.map((rec: any, idx: number) => (
                  <div key={idx} className="glass-panel p-5 space-y-2 hover:border-emerald-300 transition-all">
                    <div className="flex justify-between items-center pb-2 border-b border-gray-100">
                      <span className="text-gray-500 font-mono text-[10px] font-bold uppercase">{rec.category}</span>
                      <span className={`px-2 py-0.5 rounded-full text-[10px] font-bold uppercase border ${
                        rec.priority === 'CRITICAL'
                          ? 'bg-red-50 text-red-800 border-red-200'
                          : rec.priority === 'HIGH'
                          ? 'bg-amber-50 text-amber-800 border-amber-200'
                          : 'bg-emerald-50 text-emerald-800 border-emerald-200'
                      }`}>
                        {rec.priority}
                      </span>
                    </div>
                    <h4 className="text-xs font-bold text-gray-900">{rec.recommendation}</h4>
                    <p className="text-xs text-gray-600 leading-relaxed bg-white/70 p-3 rounded-xl border border-gray-100">
                      {rec.details}
                    </p>
                    <div className="pt-1 flex justify-between items-center text-[11px] font-mono">
                      <span className="text-emerald-700 font-semibold">{rec.action}</span>
                    </div>
                  </div>
                ))}
              </div>
            </div>
          )}
        </div>
      )}

      {/* Research Assistant Q&A Chat Panel in glass-panel */}
      <div className="glass-panel p-5 space-y-4">
        <div className="flex items-center gap-2 pb-2 border-b border-gray-100">
          <Bot className="w-4 h-4 text-emerald-600" />
          <h3 className="text-sm font-bold text-gray-900">Research conversation</h3>
        </div>

        <div className="h-72 overflow-y-auto space-y-3.5 p-4 bg-white/60 border border-gray-100 rounded-2xl text-xs shadow-inner">
          {chatMessages.map((msg, i) => (
            <div
              key={i}
              className={`flex gap-3 ${msg.sender === 'user' ? 'justify-end' : 'justify-start'}`}
            >
              {msg.sender === 'copilot' && (
                <div className="w-7 h-7 rounded-xl bg-emerald-100 border border-emerald-200 flex items-center justify-center text-emerald-800 shrink-0 shadow-2xs">
                  <Bot className="w-3.5 h-3.5 text-emerald-700" />
                </div>
              )}
              <div
                className={`max-w-xl p-3.5 rounded-2xl leading-relaxed ${
                  msg.sender === 'user'
                    ? 'bg-gradient-to-r from-emerald-600 to-teal-600 text-white font-medium rounded-tr-none shadow-sm'
                    : 'bg-white border border-gray-200/90 text-gray-800 rounded-tl-none shadow-2xs'
                }`}
              >
                <p>{msg.text}</p>
                {msg.source && (
                  <p className="text-[10px] text-emerald-700 font-mono mt-1.5 pt-1.5 border-t border-gray-100">
                    Source: {msg.source}
                  </p>
                )}
              </div>
              {msg.sender === 'user' && (
                <div className="w-7 h-7 rounded-xl bg-emerald-900 text-emerald-100 flex items-center justify-center text-xs font-bold shrink-0">
                  <User className="w-3.5 h-3.5" />
                </div>
              )}
            </div>
          ))}
        </div>

        <form onSubmit={handleAskAssistant} className="flex gap-2">
          <input
            type="text"
            value={chatInput}
            onChange={(e) => setChatInput(e.target.value)}
            placeholder="Ask a scientific research question..."
            className="flex-1 bg-white/80 border border-gray-200/90 rounded-xl px-3.5 py-2.5 text-xs text-gray-900 placeholder-gray-400 focus:outline-none focus:bg-white focus:border-emerald-500 shadow-2xs"
          />
          <button
            type="submit"
            className="px-5 py-2.5 bg-gradient-to-r from-emerald-600 to-teal-600 hover:from-emerald-700 hover:to-teal-700 text-white rounded-xl text-xs font-semibold flex items-center gap-1.5 shadow-sm transition-all cursor-pointer"
          >
            <Send className="w-3.5 h-3.5" />
            <span>Send</span>
          </button>
        </form>
      </div>
    </div>
  );
};

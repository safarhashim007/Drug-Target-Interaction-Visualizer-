import React, { useState } from 'react';
import { Card } from '@/components/ui/Card';
import { Badge } from '@/components/ui/Badge';
import { LoadingSkeleton } from '@/components/ui/LoadingSkeleton';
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
} from 'lucide-react';

export const CopilotPage: React.FC = () => {
  const { smilesInput, targetInput } = useAppStore();
  const [query, setQuery] = useState(smilesInput || 'Aspirin');
  const [target, setTarget] = useState(targetInput || 'EGFR');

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
      text: 'Hello! I am your AI Drug Discovery Copilot. Run a master workflow or ask me questions about binding affinity, ADMET liabilities, docking, or lead optimization.',
    },
  ]);

  const handleRunWorkflow = async (e: React.FormEvent) => {
    e.preventDefault();
    if (!query.trim()) return;

    setLoading(true);
    setError(null);
    setProgress(10);
    setCurrentStep('Resolving Compound & Descriptors...');

    try {
      const res: any = await apiClient.post('/copilot/run', {
        smiles_or_name: query.trim(),
        target_symbol: target.trim(),
        async_mode: false,
      });

      setProgress(100);
      setCurrentStep('Completed Master Workflow');
      setResults(res);
    } catch (err: any) {
      setError(err.message || 'Workflow execution failed');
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
          text: 'Apologies, I encountered an error processing your query against current context.',
        },
      ]);
    }
  };

  return (
    <div className="space-y-6">
      {/* Header */}
      <div className="flex justify-between items-start">
        <div>
          <h2 className="text-xl font-bold text-white tracking-tight flex items-center gap-2">
            <Sparkles className="w-6 h-6 text-blue-400" />
            AI Drug Discovery Copilot & Research Assistant
          </h2>
          <p className="text-xs text-gray-400 mt-1">
            Automated 14-step computational drug discovery orchestrator: Descriptors $\rightarrow$ ADMET $\rightarrow$ Affinity $\rightarrow$ Virtual Screening $\rightarrow$ Docking $\rightarrow$ Repurposing $\rightarrow$ Lead Opt.
          </p>
        </div>
      </div>

      {/* Workflow Run Card */}
      <Card title="Copilot Master Workflow Orchestrator" subtitle="Enter Drug Name or SMILES to execute complete discovery suite">
        <form onSubmit={handleRunWorkflow} className="space-y-4">
          <div className="flex flex-col sm:flex-row gap-3">
            <div className="flex-1">
              <label className="text-[10px] uppercase text-gray-400 font-mono">Drug Name or SMILES</label>
              <input
                type="text"
                value={query}
                onChange={(e) => setQuery(e.target.value)}
                placeholder="e.g. Aspirin, Ibuprofen, or CC(=O)OC1=CC=CC=C1C(=O)O..."
                className="w-full mt-1 bg-[#090d16] border border-[#1f293d] rounded-lg px-3 py-2 text-xs text-gray-200 placeholder-gray-500 font-mono focus:border-blue-500"
              />
            </div>

            <div className="w-full sm:w-48">
              <label className="text-[10px] uppercase text-gray-400 font-mono">Primary Target Symbol</label>
              <input
                type="text"
                value={target}
                onChange={(e) => setTarget(e.target.value)}
                placeholder="e.g. EGFR, HER2..."
                className="w-full mt-1 bg-[#090d16] border border-[#1f293d] rounded-lg px-3 py-2 text-xs text-gray-200 font-mono focus:border-blue-500"
              />
            </div>

            <div className="flex items-end">
              <button
                type="submit"
                disabled={loading}
                className="w-full sm:w-auto px-5 py-2 bg-gradient-to-r from-blue-600 to-indigo-600 hover:from-blue-500 hover:to-indigo-500 disabled:opacity-50 text-white text-xs font-bold rounded-lg shadow-lg shadow-blue-500/20 flex items-center justify-center gap-2 transition-all"
              >
                {loading ? <Sparkles className="w-4 h-4 animate-spin" /> : <Play className="w-4 h-4" />}
                <span>{loading ? 'Orchestrating...' : 'Run Copilot Workflow'}</span>
              </button>
            </div>
          </div>

          {loading && (
            <div className="space-y-2 pt-2">
              <div className="flex justify-between text-xs font-mono">
                <span className="text-blue-400 font-semibold flex items-center gap-1.5">
                  <Activity className="w-3.5 h-3.5 animate-pulse" /> {currentStep}
                </span>
                <span className="text-gray-400">{progress}%</span>
              </div>
              <div className="w-full bg-[#090d16] h-2 rounded-full overflow-hidden border border-[#1f293d]">
                <div
                  className="bg-gradient-to-r from-blue-500 to-indigo-500 h-full rounded-full transition-all duration-300"
                  style={{ width: `${progress}%` }}
                />
              </div>
            </div>
          )}

          {error && <p className="text-xs text-red-400 font-mono mt-2">{error}</p>}
        </form>
      </Card>

      {/* Results View */}
      {results && (
        <div className="space-y-6">
          {/* AI Recommendations Cards */}
          <Card title="AI Copilot Recommendations" subtitle="Rule-based deterministic insights & priority action alerts">
            <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
              {results.recommendations.map((rec: any, idx: number) => (
                <div key={idx} className="p-4 bg-[#090d16] border border-[#1f293d] rounded-xl space-y-2 font-mono text-xs">
                  <div className="flex justify-between items-center">
                    <span className="text-gray-400 text-[10px]">{rec.category}</span>
                    <Badge
                      variant={
                        rec.priority === 'CRITICAL'
                          ? 'danger'
                          : rec.priority === 'HIGH'
                          ? 'warning'
                          : 'indigo'
                      }
                    >
                      {rec.priority}
                    </Badge>
                  </div>
                  <h4 className="text-sm font-bold text-white font-sans">{rec.recommendation}</h4>
                  <p className="text-xs text-gray-400 font-sans leading-relaxed">{rec.details}</p>
                  <div className="pt-2 border-t border-[#1f293d] flex justify-between items-center text-[11px]">
                    <span className="text-blue-400 font-semibold">{rec.action}</span>
                  </div>
                </div>
              ))}
            </div>
          </Card>

          {/* Key Metrics Grid */}
          <div className="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-4 gap-4">
            <div className="p-4 bg-[#111827] border border-[#1f293d] rounded-xl">
              <p className="text-[10px] uppercase text-gray-400 font-semibold">QED Score</p>
              <p className="text-2xl font-bold text-white mt-1">{results.molecular_intelligence?.qed ?? '-'}</p>
              <p className="text-[10px] text-gray-500 mt-1 font-mono">Quantitative Estimate</p>
            </div>

            <div className="p-4 bg-[#111827] border border-[#1f293d] rounded-xl">
              <p className="text-[10px] uppercase text-gray-400 font-semibold">Aqueous Solubility</p>
              <p className="text-2xl font-bold text-blue-400 mt-1">
                {results.admet?.predictions?.solubility?.logs ?? '-'} <span className="text-xs font-normal">log mol/L</span>
              </p>
              <p className="text-[10px] text-gray-500 mt-1 font-mono">MoleculeNet ESOL RF</p>
            </div>

            <div className="p-4 bg-[#111827] border border-[#1f293d] rounded-xl">
              <p className="text-[10px] uppercase text-gray-400 font-semibold">Target Affinity (pKd)</p>
              <p className="text-2xl font-bold text-emerald-400 mt-1">
                {results.binding_affinity?.prediction?.affinity_pkd ?? '-'}
              </p>
              <p className="text-[10px] text-gray-500 mt-1 font-mono">Target: {target}</p>
            </div>

            <div className="p-4 bg-[#111827] border border-[#1f293d] rounded-xl">
              <p className="text-[10px] uppercase text-gray-400 font-semibold">Docking Energy</p>
              <p className="text-2xl font-bold text-purple-400 mt-1">
                {results.docking?.docking?.best_pose?.binding_energy_kcal ?? '-'} <span className="text-xs font-normal">kcal/mol</span>
              </p>
              <p className="text-[10px] text-gray-500 mt-1 font-mono">AutoDock Vina Engine</p>
            </div>
          </div>

          {/* Module Explanations */}
          <Card title="Module-by-Module Scientific Explanations" subtitle="Source module provenance citations">
            <div className="space-y-3 font-sans text-xs">
              {results.explanations.map((exp: any, idx: number) => (
                <div key={idx} className="p-3.5 bg-[#090d16] border border-[#1f293d] rounded-lg space-y-1">
                  <div className="flex justify-between items-center">
                    <span className="text-indigo-400 font-semibold text-[11px] font-mono">{exp.module}</span>
                    <span className="text-gray-400 text-[10px] font-mono">{exp.title}</span>
                  </div>
                  <p className="text-gray-300 leading-relaxed">{exp.explanation}</p>
                </div>
              ))}
            </div>
          </Card>
        </div>
      )}

      {/* Research Assistant Chat Interface */}
      <Card title="Research Assistant Q&A Chat Panel" subtitle="Ask questions against active workflow results (Deterministic Answer Engine)">
        <div className="space-y-4">
          <div className="h-64 overflow-y-auto space-y-3 p-3 bg-[#090d16] border border-[#1f293d] rounded-xl font-sans text-xs">
            {chatMessages.map((msg, i) => (
              <div
                key={i}
                className={`flex gap-3 ${msg.sender === 'user' ? 'justify-end' : 'justify-start'}`}
              >
                {msg.sender === 'copilot' && (
                  <div className="w-7 h-7 rounded-full bg-blue-900/60 border border-blue-500/30 flex items-center justify-center text-blue-400 shrink-0">
                    <Bot className="w-4 h-4" />
                  </div>
                )}
                <div
                  className={`max-w-xl p-3 rounded-xl leading-relaxed ${
                    msg.sender === 'user'
                      ? 'bg-blue-600 text-white font-medium'
                      : 'bg-[#111827] border border-[#1f293d] text-gray-200'
                  }`}
                >
                  <p>{msg.text}</p>
                  {msg.source && (
                    <p className="text-[10px] text-blue-400 font-mono mt-1 pt-1 border-t border-[#1f293d]">
                      Source: {msg.source}
                    </p>
                  )}
                </div>
              </div>
            ))}
          </div>

          <form onSubmit={handleAskAssistant} className="flex gap-2">
            <input
              type="text"
              value={chatInput}
              onChange={(e) => setChatInput(e.target.value)}
              placeholder="Ask a question (e.g. 'What is the best predicted target?', 'Why is BBB low?', 'What should I optimize?')..."
              className="flex-1 bg-[#090d16] border border-[#1f293d] rounded-lg px-3 py-2 text-xs text-gray-200 placeholder-gray-500 focus:border-blue-500 font-sans"
            />
            <button
              type="submit"
              className="px-4 py-2 bg-blue-600 hover:bg-blue-500 text-white rounded-lg text-xs font-semibold flex items-center gap-1.5 transition-colors"
            >
              <Send className="w-3.5 h-3.5" />
              <span>Ask</span>
            </button>
          </form>
        </div>
      </Card>
    </div>
  );
};

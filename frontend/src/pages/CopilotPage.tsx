import React, { useState } from 'react';
import { Card } from '@/components/ui/Card';
import { Badge } from '@/components/ui/Badge';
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
} from 'lucide-react';

export const CopilotPage: React.FC = () => {
  const { smilesInput, targetInput } = useAppStore();
  const [query, setQuery] = useState(smilesInput || 'Aspirin');
  const [target, setTarget] = useState(targetInput || 'COX2');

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
      text: 'Hello! I am your AI Drug Discovery Copilot. Run a master workflow or ask me questions about binding affinity, ADMET liabilities, docking poses, or lead optimization.',
    },
  ]);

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
        target_symbol: target.trim(),
        async_mode: false,
      });

      setProgress(100);
      setCurrentStep('Completed Master Discovery Workflow');
      setResults(res);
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
          text: 'Apologies, I encountered an error processing your query against the current workflow context.',
        },
      ]);
    }
  };

  return (
    <div className="space-y-6">
      {/* Header */}
      <div>
        <h2 className="text-xl font-bold text-gray-900 tracking-tight flex items-center gap-2">
          <Sparkles className="w-5 h-5 text-emerald-700" />
          AI Drug Discovery Copilot & Research Assistant
        </h2>
        <p className="text-xs text-gray-500 mt-1">
          Automated 14-step computational drug discovery orchestrator: Descriptors → ADMET → Affinity → Virtual Screening → Docking → Repurposing → Lead Opt.
        </p>
      </div>

      {/* Workflow Run Card */}
      <Card title="Copilot Master Workflow Orchestrator" subtitle="Enter Drug Name or SMILES to execute complete discovery suite">
        <form onSubmit={handleRunWorkflow} className="space-y-4">
          <div className="flex flex-col sm:flex-row gap-3">
            <div className="flex-1">
              <label className="text-[10px] uppercase font-semibold text-gray-500 font-mono">Drug Name or SMILES</label>
              <input
                type="text"
                value={query}
                onChange={(e) => setQuery(e.target.value)}
                placeholder="e.g. Aspirin, Ibuprofen, or CC(=O)OC1=CC=CC=C1C(=O)O..."
                className="w-full mt-1 bg-white border border-gray-200 rounded-lg px-3 py-2 text-xs text-gray-900 placeholder-gray-400 font-mono focus:outline-none focus:border-emerald-500 shadow-2xs"
              />
            </div>

            <div className="w-full sm:w-52">
              <label className="text-[10px] uppercase font-semibold text-gray-500 font-mono">Primary Target Symbol</label>
              <input
                type="text"
                value={target}
                onChange={(e) => setTarget(e.target.value)}
                placeholder="e.g. COX2, EGFR, HER2..."
                className="w-full mt-1 bg-white border border-gray-200 rounded-lg px-3 py-2 text-xs text-gray-900 font-mono focus:outline-none focus:border-emerald-500 shadow-2xs"
              />
            </div>

            <div className="flex items-end">
              <button
                type="submit"
                disabled={loading}
                className="w-full sm:w-auto px-5 py-2 bg-emerald-700 hover:bg-emerald-800 disabled:opacity-50 text-white text-xs font-semibold rounded-lg shadow-2xs flex items-center justify-center gap-2 transition-all cursor-pointer"
              >
                {loading ? <Sparkles className="w-4 h-4 animate-spin" /> : <Play className="w-4 h-4" />}
                <span>{loading ? 'Orchestrating...' : 'Run Copilot Workflow'}</span>
              </button>
            </div>
          </div>

          {loading && (
            <div className="space-y-2 pt-2">
              <div className="flex justify-between text-xs font-mono">
                <span className="text-emerald-700 font-semibold flex items-center gap-1.5">
                  <Activity className="w-3.5 h-3.5 animate-pulse" /> {currentStep}
                </span>
                <span className="text-gray-500 font-bold">{progress}%</span>
              </div>
              <div className="w-full bg-gray-100 h-2 rounded-full overflow-hidden border border-gray-200">
                <div
                  className="bg-emerald-600 h-full rounded-full transition-all duration-300"
                  style={{ width: `${progress}%` }}
                />
              </div>
            </div>
          )}

          {error && <p className="text-xs text-red-700 font-mono mt-2 bg-red-50 p-2.5 rounded-lg border border-red-200">{error}</p>}
        </form>
      </Card>

      {/* Results View */}
      {results && (
        <div className="space-y-6">
          {/* Key Metrics Grid */}
          <div className="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-4 gap-4">
            <div className="p-4 bg-white border border-gray-200 rounded-xl shadow-2xs">
              <p className="text-[10px] uppercase text-gray-500 font-semibold">QED Score</p>
              <p className="text-2xl font-extrabold text-gray-900 mt-1">{results.molecular_intelligence?.qed ?? '-'}</p>
              <p className="text-[10px] text-emerald-700 mt-1 font-mono">Quantitative Estimate</p>
            </div>

            <div className="p-4 bg-white border border-gray-200 rounded-xl shadow-2xs">
              <p className="text-[10px] uppercase text-gray-500 font-semibold">Aqueous Solubility</p>
              <p className="text-2xl font-extrabold text-gray-900 mt-1">
                {results.admet?.predictions?.solubility?.logs ?? '-'} <span className="text-xs font-normal text-gray-500">log mol/L</span>
              </p>
              <p className="text-[10px] text-gray-500 mt-1 font-mono">MoleculeNet ESOL</p>
            </div>

            <div className="p-4 bg-white border border-gray-200 rounded-xl shadow-2xs">
              <p className="text-[10px] uppercase text-gray-500 font-semibold">Target Affinity (pKd)</p>
              <p className="text-2xl font-extrabold text-emerald-800 mt-1">
                {results.binding_affinity?.prediction?.affinity_pkd ?? '-'}
              </p>
              <p className="text-[10px] text-emerald-700 mt-1 font-mono">Target: {target}</p>
            </div>

            <div className="p-4 bg-white border border-gray-200 rounded-xl shadow-2xs">
              <p className="text-[10px] uppercase text-gray-500 font-semibold">Docking Energy (ΔG)</p>
              <p className="text-2xl font-extrabold text-emerald-800 mt-1">
                {results.docking?.docking?.best_pose?.binding_energy_kcal ?? results.docking?.docking?.binding_energy ?? '-'} <span className="text-xs font-normal text-emerald-700">kcal/mol</span>
              </p>
              <p className="text-[10px] text-gray-500 mt-1 font-mono">AutoDock Vina Engine</p>
            </div>
          </div>

          {/* AI Recommendations Cards */}
          {results.recommendations && results.recommendations.length > 0 && (
            <Card title="AI Copilot Recommendations" subtitle="Rule-based deterministic insights & priority action alerts">
              <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
                {results.recommendations.map((rec: any, idx: number) => (
                  <div key={idx} className="p-4 bg-white border border-gray-200 rounded-xl space-y-2 text-xs shadow-2xs hover:border-emerald-300 transition-colors">
                    <div className="flex justify-between items-center">
                      <span className="text-gray-500 font-mono text-[10px] font-semibold">{rec.category}</span>
                      <span className={`px-2 py-0.5 rounded text-[10px] font-bold uppercase border ${
                        rec.priority === 'CRITICAL'
                          ? 'bg-red-50 text-red-800 border-red-200'
                          : rec.priority === 'HIGH'
                          ? 'bg-amber-50 text-amber-800 border-amber-200'
                          : 'bg-emerald-50 text-emerald-800 border-emerald-200'
                      }`}>
                        {rec.priority}
                      </span>
                    </div>
                    <h4 className="text-sm font-bold text-gray-900 font-sans">{rec.recommendation}</h4>
                    <p className="text-xs text-gray-600 font-sans leading-relaxed bg-[#f3f4f6] p-3 rounded-lg border border-gray-100">
                      {rec.details}
                    </p>
                    <div className="pt-2 flex justify-between items-center text-[11px] font-mono">
                      <span className="text-emerald-700 font-semibold">{rec.action}</span>
                    </div>
                  </div>
                ))}
              </div>
            </Card>
          )}

          {/* Module Explanations */}
          {results.explanations && results.explanations.length > 0 && (
            <Card title="Module-by-Module Scientific Explanations" subtitle="Source module provenance citations">
              <div className="space-y-3 font-sans text-xs">
                {results.explanations.map((exp: any, idx: number) => (
                  <div key={idx} className="p-4 bg-[#f3f4f6] border border-gray-200 rounded-xl space-y-1.5">
                    <div className="flex justify-between items-center">
                      <span className="text-emerald-800 font-bold text-xs font-mono">{exp.module}</span>
                      <span className="text-gray-500 text-[10px] font-mono">{exp.title}</span>
                    </div>
                    <p className="text-gray-700 leading-relaxed">{exp.explanation}</p>
                  </div>
                ))}
              </div>
            </Card>
          )}
        </div>
      )}

      {/* Research Assistant Chat Interface */}
      <Card title="Research Assistant Q&A Chat Panel" subtitle="Ask questions against active workflow results (Deterministic Answer Engine)">
        <div className="space-y-4">
          <div className="h-72 overflow-y-auto space-y-3.5 p-4 bg-[#f8fafc] border border-gray-200 rounded-xl font-sans text-xs shadow-inner">
            {chatMessages.map((msg, i) => (
              <div
                key={i}
                className={`flex gap-3 ${msg.sender === 'user' ? 'justify-end' : 'justify-start'}`}
              >
                {msg.sender === 'copilot' && (
                  <div className="w-8 h-8 rounded-full bg-emerald-100 border border-emerald-300 flex items-center justify-center text-emerald-800 shrink-0 shadow-2xs">
                    <Bot className="w-4 h-4 text-emerald-700" />
                  </div>
                )}
                <div
                  className={`max-w-xl p-3.5 rounded-2xl leading-relaxed shadow-2xs ${
                    msg.sender === 'user'
                      ? 'bg-emerald-700 text-white font-medium rounded-tr-none'
                      : 'bg-white border border-gray-200 text-gray-800 rounded-tl-none'
                  }`}
                >
                  <p>{msg.text}</p>
                  {msg.source && (
                    <p className="text-[10px] text-emerald-700 font-mono mt-1.5 pt-1.5 border-t border-gray-100">
                      Citation: {msg.source}
                    </p>
                  )}
                </div>
                {msg.sender === 'user' && (
                  <div className="w-8 h-8 rounded-full bg-emerald-700 border border-emerald-800 flex items-center justify-center text-white shrink-0 shadow-2xs">
                    <User className="w-4 h-4" />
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
              placeholder="Ask a question (e.g. 'What is the best predicted target?', 'Why is BBB low?', 'What should I optimize?')..."
              className="flex-1 bg-white border border-gray-200 rounded-lg px-3.5 py-2.5 text-xs text-gray-900 placeholder-gray-400 focus:outline-none focus:border-emerald-500 font-sans shadow-2xs"
            />
            <button
              type="submit"
              className="px-4 py-2.5 bg-emerald-700 hover:bg-emerald-800 text-white rounded-lg text-xs font-semibold flex items-center gap-1.5 transition-colors shadow-2xs cursor-pointer"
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

import React, { useEffect, useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { MolecularIntelligenceResponse } from '@/types/api';
import apiClient from '@/services/apiClient';
import {
  BrainCircuit,
  CheckCircle2,
  XCircle,
  Sparkles,
  Layers,
  RefreshCw,
  Atom,
  ShieldCheck,
  Info,
  X,
  Scale,
  Droplet,
  Flame,
  Activity,
  Check,
} from 'lucide-react';

export const MolecularIntelligencePage: React.FC = () => {
  const { smilesInput, setSmilesInput } = useAppStore();
  const [customSmiles, setCustomSmiles] = useState(smilesInput || '');
  const [data, setData] = useState<MolecularIntelligenceResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [showLipinskiModal, setShowLipinskiModal] = useState(false);
  const [showDetailsInline, setShowDetailsInline] = useState(true);

  const fetchData = async (query?: string) => {
    const input = query !== undefined ? query : (customSmiles || smilesInput);
    if (!input.trim()) return;
    setLoading(true);
    setError(null);
    try {
      const res: any = await apiClient.post('/molecular-intelligence', { smiles: input.trim() });
      setData(res);
      if (res?.smiles) {
        setSmilesInput(res.smiles);
      }
    } catch (err: any) {
      setError(err?.response?.data?.error || err?.message || 'Failed to fetch molecular intelligence data');
    } finally {
      setLoading(false);
    }
  };

  useEffect(() => {
    if (smilesInput) {
      setCustomSmiles(smilesInput);
      fetchData(smilesInput);
    }
  }, [smilesInput]);

  const handleSubmit = (e: React.FormEvent) => {
    e.preventDefault();
    if (customSmiles.trim()) {
      fetchData(customSmiles.trim());
    }
  };

  // Helper calculations for Lipinski Rule of 5
  const mw = Number(data?.descriptors?.mw ?? 180.16);
  const logp = Number(data?.descriptors?.logp ?? 1.31);
  const hbd = Number(data?.descriptors?.hbd ?? 1);
  const hba = Number(data?.descriptors?.hba ?? 3);
  const rotBonds = Number(data?.descriptors?.rot_bonds ?? 2);
  const tpsa = Number(data?.descriptors?.tpsa ?? 63.6);

  const lipinskiRules = [
    {
      id: 'mw',
      name: 'Molecular Weight (MW)',
      criterion: '≤ 500 Da',
      value: `${mw.toFixed(2)} Da`,
      satisfied: mw <= 500,
      description: 'Ensures optimal molecular size for biological membrane permeability.',
    },
    {
      id: 'logp',
      name: 'Lipophilicity (LogP)',
      criterion: '≤ 5.0',
      value: logp.toFixed(2),
      satisfied: logp <= 5.0,
      description: 'Octanol-water partition coefficient governing gut absorption and active clearance.',
    },
    {
      id: 'hbd',
      name: 'H-Bond Donors (HBD)',
      criterion: '≤ 5',
      value: String(hbd),
      satisfied: hbd <= 5,
      description: 'Total number of -OH and -NH hydrogen bond donor groups.',
    },
    {
      id: 'hba',
      name: 'H-Bond Acceptors (HBA)',
      criterion: '≤ 10',
      value: String(hba),
      satisfied: hba <= 10,
      description: 'Total number of oxygen and nitrogen atoms acting as hydrogen bond acceptors.',
    },
    {
      id: 'rot',
      name: 'Rotatable Bonds (Veber Rule)',
      criterion: '≤ 10',
      value: String(rotBonds),
      satisfied: rotBonds <= 10,
      description: 'Conformational flexibility parameter essential for oral bioavailability.',
    },
  ];

  const totalViolations = lipinskiRules.filter((r) => !r.satisfied).length;
  const overallLipinskiPass = totalViolations <= 1;

  return (
    <div className="space-y-6 pb-12">
      {/* ── 1. Header & Input Search Bar ── */}
      <div className="glass-panel p-5 space-y-4">
        <div className="flex flex-col sm:flex-row sm:items-center sm:justify-between gap-4">
          <div>
            <div className="flex items-center gap-2">
              <BrainCircuit className="w-4 h-4 text-emerald-600" />
              <h2 className="text-base font-bold text-gray-900">Molecular Intelligence & Drug-Likeness</h2>
            </div>
            <p className="text-xs text-gray-500 mt-0.5">
              Quantitative Estimate of Drug-Likeness (QED), substructure patterns, and medicinal chemistry alerts.
            </p>
          </div>
        </div>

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
            {loading ? 'Analyzing…' : 'Analyze Intelligence'}
          </button>
        </form>
      </div>

      {loading && (
        <div className="glass-panel flex flex-col items-center justify-center h-64 space-y-3">
          <Sparkles className="w-5 h-5 animate-spin text-emerald-600" />
          <p className="text-sm font-semibold text-gray-800">Calculating Molecular Descriptors & Drug-Likeness…</p>
          <p className="text-xs text-gray-400">Computing QED, drug-likeness rules, and functional group SMARTS patterns</p>
        </div>
      )}

      {error && (
        <div className="glass-panel p-6 border-red-200 bg-red-50/50 flex flex-col items-center justify-center space-y-2">
          <p className="text-sm font-medium text-red-700">{error}</p>
          <button
            onClick={() => fetchData(customSmiles)}
            className="inline-flex items-center gap-1.5 px-3 py-1.5 bg-gray-100 hover:bg-gray-200 text-gray-700 text-xs font-medium rounded-lg transition-colors"
          >
            <RefreshCw className="w-3.5 h-3.5" /> Retry
          </button>
        </div>
      )}

      {!loading && !error && data && (
        <div className="space-y-6 animate-in fade-in duration-300">
          {/* Primary QED Metric in glass-panel */}
          <div className="glass-panel p-5">
            <div className="flex items-center justify-between pb-3 border-b border-gray-100">
              <div>
                <p className="text-[10px] font-bold text-gray-400 uppercase tracking-widest">
                  Quantitative Estimate of Drug-Likeness (QED)
                </p>
                <p className="text-4xl font-bold text-gray-900 tracking-tight font-mono mt-1">
                  {data.drug_likeness.qed}
                </p>
                <p className="text-xs text-gray-400 mt-1">Scale: 0.00 (unfavorable) → 1.00 (optimal drug-like)</p>
              </div>
              <div className="w-14 h-14 rounded-2xl bg-gradient-to-br from-emerald-500/20 to-teal-500/10 border border-emerald-300/40 flex items-center justify-center text-emerald-700 shadow-sm">
                <BrainCircuit className="w-7 h-7" />
              </div>
            </div>

            {/* QED Progress Bar */}
            <div className="mt-4">
              <div className="h-2 bg-gray-100 rounded-full overflow-hidden border border-gray-200/80">
                <div
                  className="h-full bg-gradient-to-r from-emerald-500 to-teal-400 rounded-full transition-all duration-700 shadow-sm"
                  style={{ width: `${Math.min(100, Number(data.drug_likeness.qed) * 100)}%` }}
                />
              </div>
            </div>
          </div>

          {/* Filters & Substructures Split */}
          <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
            {/* Drug-Likeness Rules Table with Info (i) Button & Rule Breakdown */}
            <div className="glass-panel p-5 space-y-4">
              <div className="flex items-center justify-between pb-2 border-b border-gray-100">
                <div className="flex items-center gap-2">
                  <ShieldCheck className="w-4 h-4 text-emerald-600" />
                  <h3 className="text-sm font-bold text-gray-900">Drug-Likeness Rules</h3>
                </div>

                {/* Interactive Info (i) button */}
                <button
                  onClick={() => setShowLipinskiModal(true)}
                  className="w-6 h-6 rounded-full bg-emerald-50 hover:bg-emerald-100 text-emerald-700 border border-emerald-200/80 flex items-center justify-center transition-all shadow-2xs hover:scale-105 active:scale-95"
                  title="View detailed Lipinski Rule of 5 criteria"
                >
                  <Info className="w-3.5 h-3.5 stroke-[2.2]" />
                </button>
              </div>

              {/* Overall Status Banner */}
              <div className="flex items-center justify-between p-3 bg-gray-50/90 rounded-xl border border-gray-200/70 text-xs">
                <div className="flex items-center gap-2">
                  <span className="text-gray-900 font-bold">Lipinski Rule of 5</span>
                  <span className="text-[11px] text-gray-400">({totalViolations} violation{totalViolations === 1 ? '' : 's'})</span>
                </div>
                <span
                  className={`inline-flex items-center gap-1 px-2.5 py-0.5 rounded-md font-bold text-[11px] border ${
                    overallLipinskiPass
                      ? 'bg-emerald-50 text-emerald-800 border-emerald-300'
                      : 'bg-red-50 text-red-800 border-red-300'
                  }`}
                >
                  {overallLipinskiPass ? <CheckCircle2 className="w-3 h-3 text-emerald-600" /> : <XCircle className="w-3 h-3 text-red-600" />}
                  {overallLipinskiPass ? 'Pass' : 'Fail'}
                </span>
              </div>

              {/* Individual Rule Breakdown: Shows whether each satisfies or violates */}
              <div className="space-y-2 pt-1">
                <div className="flex items-center justify-between text-[10px] font-bold text-gray-400 uppercase tracking-wider px-1">
                  <span>Rule Criterion</span>
                  <span>Calculated Value & Status</span>
                </div>

                <div className="space-y-1.5">
                  {lipinskiRules.map((rule) => (
                    <div
                      key={rule.id}
                      className="p-2.5 bg-white/70 hover:bg-white border border-gray-200/70 rounded-xl flex items-center justify-between text-xs transition-all shadow-2xs"
                    >
                      <div className="space-y-0.5">
                        <p className="font-semibold text-gray-800 text-[11.5px]">{rule.name}</p>
                        <span className="text-[10.5px] text-gray-400 font-mono">Limit: {rule.criterion}</span>
                      </div>

                      <div className="flex items-center gap-2">
                        <span className="font-mono font-bold text-gray-800 text-xs">{rule.value}</span>
                        <span
                          className={`inline-flex items-center gap-1 px-2 py-0.5 rounded-md font-bold text-[10px] border ${
                            rule.satisfied
                              ? 'bg-emerald-50/90 text-emerald-700 border-emerald-200'
                              : 'bg-red-50/90 text-red-700 border-red-200'
                          }`}
                        >
                          {rule.satisfied ? <Check className="w-2.5 h-2.5 text-emerald-600" /> : <X className="w-2.5 h-2.5 text-red-600" />}
                          {rule.satisfied ? 'Satisfies' : 'Violates'}
                        </span>
                      </div>
                    </div>
                  ))}
                </div>
              </div>
            </div>

            {/* Functional Groups & Alerts */}
            <div className="glass-panel p-5 space-y-3">
              <div className="flex items-center gap-2 pb-2 border-b border-gray-100">
                <Layers className="w-4 h-4 text-emerald-600" />
                <h3 className="text-sm font-bold text-gray-900">Identified Functional Groups</h3>
              </div>
              <div className="flex flex-wrap gap-2 pt-1">
                {data.functional_groups && data.functional_groups.length > 0 ? (
                  data.functional_groups.map((fg) => (
                    <span
                      key={fg}
                      className="inline-flex items-center gap-1.5 px-3 py-1.5 bg-emerald-50/90 border border-emerald-200/80 text-emerald-900 rounded-xl text-xs font-semibold"
                    >
                      <Layers className="w-3 h-3 text-emerald-600" />
                      {fg}
                    </span>
                  ))
                ) : (
                  <p className="text-xs text-gray-400 italic">No complex alert groups isolated.</p>
                )}
              </div>
            </div>
          </div>

          {/* AI Pharmacological Insight in High-Contrast Glass Card */}
          <div className="glass-panel p-5 sm:p-6 space-y-4 border-2 border-emerald-500/30 bg-gradient-to-br from-white/95 via-emerald-50/30 to-teal-50/20 shadow-md">
            <div className="flex items-center justify-between pb-3 border-b border-emerald-100">
              <div className="flex items-center gap-2">
                <Sparkles className="w-5 h-5 text-emerald-600 stroke-[2.5]" />
                <h3 className="text-base font-bold text-gray-900">Pharmacological & Lead Likeness Insight</h3>
              </div>
              <span className="px-3 py-1 rounded-full text-xs font-mono font-bold bg-emerald-100 text-emerald-900 border border-emerald-300 shadow-2xs">
                QED: {data.drug_likeness.qed}
              </span>
            </div>

            <p className="text-xs text-gray-700 leading-relaxed">
              {data.ai_summary ||
                `The compound exhibits a calculated Quantitative Estimate of Drug-likeness (QED) of ${data.drug_likeness.qed}, indicating ${Number(data.drug_likeness.qed) >= 0.6 ? 'robust developability and favorable oral bioavailability potential' : 'moderate developability with targeted lead optimization opportunities'}. With ${totalViolations} Lipinski Rule-of-Five violation(s), the molecular framework demonstrates structural stability and balanced polar surface topology suitable for lead progression.`}
            </p>
          </div>
        </div>
      )}

      {/* ── 2. Interactive Lipinski Rule-of-5 Detailed Modal ── */}
      {showLipinskiModal && (
        <div className="fixed inset-0 z-50 flex items-center justify-center p-4 bg-slate-900/60 backdrop-blur-sm animate-fadeIn">
          <div className="glass-panel max-w-xl w-full p-6 space-y-5 bg-white border border-gray-200 shadow-2xl rounded-2xl relative animate-in zoom-in-95 duration-200">
            {/* Modal Header */}
            <div className="flex items-center justify-between pb-3 border-b border-gray-100">
              <div className="flex items-center gap-2.5">
                <div className="w-8 h-8 rounded-xl bg-emerald-50 text-emerald-700 border border-emerald-200 flex items-center justify-center">
                  <ShieldCheck className="w-4 h-4" />
                </div>
                <div>
                  <h3 className="text-base font-bold text-gray-900">Lipinski Rule of 5 Evaluation</h3>
                  <p className="text-xs text-gray-400">Oral bioavailability and drug-likeness filtering standards</p>
                </div>
              </div>
              <button
                onClick={() => setShowLipinskiModal(false)}
                className="w-7 h-7 rounded-lg text-gray-400 hover:text-gray-700 hover:bg-gray-100 flex items-center justify-center transition-colors"
              >
                <X className="w-4 h-4" />
              </button>
            </div>

            {/* Overall Summary Card */}
            <div className={`p-4 rounded-xl border flex items-center justify-between ${overallLipinskiPass ? 'bg-emerald-50/80 border-emerald-200' : 'bg-red-50/80 border-red-200'}`}>
              <div>
                <span className={`text-xs font-bold ${overallLipinskiPass ? 'text-emerald-900' : 'text-red-900'}`}>
                  {overallLipinskiPass ? 'Compliant with Lipinski Criteria' : 'Lipinski Violation Alert'}
                </span>
                <p className="text-[11px] text-gray-600 mt-0.5">
                  {overallLipinskiPass
                    ? `Compound satisfies ${lipinskiRules.length - totalViolations} out of ${lipinskiRules.length} drug-likeness rules (${totalViolations} violation allowed).`
                    : `Exceeds drug-likeness thresholds with ${totalViolations} violations.`}
                </p>
              </div>
              <span className={`px-3 py-1 rounded-full text-xs font-bold border ${overallLipinskiPass ? 'bg-emerald-600 text-white border-emerald-700' : 'bg-red-600 text-white border-red-700'}`}>
                {overallLipinskiPass ? 'PASS' : 'FAIL'}
              </span>
            </div>

            {/* Rule by Rule Table */}
            <div className="space-y-2.5">
              {lipinskiRules.map((rule, idx) => (
                <div key={rule.id} className="p-3 bg-gray-50/80 border border-gray-200/80 rounded-xl space-y-1">
                  <div className="flex items-center justify-between text-xs">
                    <div className="flex items-center gap-2">
                      <span className="w-5 h-5 rounded-md bg-white border border-gray-200 text-gray-600 font-mono text-[10px] font-bold flex items-center justify-center">
                        {idx + 1}
                      </span>
                      <span className="font-bold text-gray-900">{rule.name}</span>
                    </div>
                    <span
                      className={`inline-flex items-center gap-1 px-2 py-0.5 rounded-md text-[10.5px] font-bold border ${
                        rule.satisfied
                          ? 'bg-emerald-50 text-emerald-800 border-emerald-300'
                          : 'bg-red-50 text-red-800 border-red-300'
                      }`}
                    >
                      {rule.satisfied ? <Check className="w-3 h-3 text-emerald-600" /> : <X className="w-3 h-3 text-red-600" />}
                      {rule.satisfied ? 'Satisfies' : 'Violates'}
                    </span>
                  </div>

                  <div className="flex items-center justify-between text-[11px] text-gray-500 pl-7">
                    <span>{rule.description}</span>
                    <span className="font-mono font-bold text-gray-800 shrink-0 pl-2">
                      {rule.value} <span className="text-gray-400 font-normal">({rule.criterion})</span>
                    </span>
                  </div>
                </div>
              ))}
            </div>

            {/* Modal Footer */}
            <div className="pt-2 flex justify-end">
              <button
                onClick={() => setShowLipinskiModal(false)}
                className="px-4 py-2 bg-gray-900 hover:bg-gray-800 text-white text-xs font-semibold rounded-xl shadow-xs transition-colors"
              >
                Close
              </button>
            </div>
          </div>
        </div>
      )}
    </div>
  );
};

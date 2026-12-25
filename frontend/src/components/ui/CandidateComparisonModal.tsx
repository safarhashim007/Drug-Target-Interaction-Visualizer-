import React, { useEffect, useRef, useState } from 'react';
import {
  X,
  Layers,
  Sparkles,
  Award,
  ArrowUpDown,
  CheckCircle2,
  AlertTriangle,
  ChevronRight,
  Filter,
  Plus,
  Loader2,
} from 'lucide-react';
import { prioritizeCandidates } from '@/services/intelligenceService';
import { PrioritizedCandidateItem, PrioritizationResponse } from '@/types/intelligence';

interface CandidateComparisonModalProps {
  isOpen: boolean;
  onClose: () => void;
  targetSymbol?: string;
  initialCandidates?: Array<{ name: string; smiles: string; [key: string]: any }>;
}

const DEFAULT_PRESET_CANDIDATES = [
  {
    name: 'Gefitinib (EGFR Inhibitor)',
    smiles: 'COC1=C(C=C2C(=C1)N=CN=C2NC3=CC(=C(C=C3)F)Cl)OCCCN4CCOCC4',
  },
  {
    name: 'Erlotinib (EGFR Inhibitor)',
    smiles: 'COCCOC1=C(C=C2C(=C1)N=CN=C2NC3=CC=CC(=C3)C#C)OCCOC',
  },
  {
    name: 'Aspirin (NSAID Reference)',
    smiles: 'CC(=O)OC1=CC=CC=C1C(=O)O',
  },
  {
    name: 'Imatinib (Kinase Inhibitor)',
    smiles: 'CC1=C(C=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)NC4=NC=CC(=N4)C5=CN=CC=C5',
  },
  {
    name: 'Lapatinib (Dual EGFR/HER2)',
    smiles: 'CS(=O)(=O)CCNCC1=CC=C(O1)C2=CC3=C(C=C2)N=CN=C3NC4=CC(=C(C=C4)OCC5=CC(=CC=C5)F)Cl',
  },
];

export const CandidateComparisonModal: React.FC<CandidateComparisonModalProps> = ({
  isOpen,
  onClose,
  targetSymbol = 'EGFR',
  initialCandidates,
}) => {
  const [candidatesList, setCandidatesList] = useState(
    initialCandidates && initialCandidates.length > 0
      ? initialCandidates
      : DEFAULT_PRESET_CANDIDATES
  );
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState('');
  const requestId = useRef(0);
  const [response, setResponse] = useState<PrioritizationResponse | null>(null);
  const [sortField, setSortField] = useState<keyof PrioritizedCandidateItem>('score');
  const [sortAsc, setSortAsc] = useState(false);

  // New candidate input
  const [newName, setNewName] = useState('');
  const [newSmiles, setNewSmiles] = useState('');

  const runPrioritization = async (listToRun = candidatesList) => {
    const id = ++requestId.current;
    setLoading(true);
    setError('');
    setResponse(null);
    try {
      const res = await prioritizeCandidates({
        target: targetSymbol,
        candidates: listToRun,
      });
      if (id !== requestId.current) return false;
      setResponse(res);
      return true;
    } catch (err) {
      if (id === requestId.current) setError('Evaluation failed. Check each SMILES and retry. No ranking is available for this request.');
      return false;
    } finally {
      if (id === requestId.current) setLoading(false);
    }
  };

  useEffect(() => {
    if (isOpen) {
      const list = initialCandidates?.length ? initialCandidates : DEFAULT_PRESET_CANDIDATES;
      setCandidatesList(list);
      runPrioritization(list);
    }
    return () => { requestId.current += 1; };
  }, [isOpen, targetSymbol]);

  if (!isOpen) return null;

  const handleAddCandidate = async (e: React.FormEvent) => {
    e.preventDefault();
    if (!newSmiles.trim()) return;
    const added = [
      ...candidatesList,
      {
        name: newName.trim() || `Candidate ${candidatesList.length + 1}`,
        smiles: newSmiles.trim(),
      },
    ];
    if (await runPrioritization(added)) {
      setCandidatesList(added);
      setNewName('');
      setNewSmiles('');
    }
  };

  const handleSort = (field: keyof PrioritizedCandidateItem) => {
    if (sortField === field) {
      setSortAsc(!sortAsc);
    } else {
      setSortField(field);
      setSortAsc(false);
    }
  };

  const sortedCandidates = response?.prioritized_candidates
    ? [...response.prioritized_candidates].sort((a, b) => {
        const valA = a[sortField];
        const valB = b[sortField];
        if (typeof valA === 'number' && typeof valB === 'number') {
          return sortAsc ? valA - valB : valB - valA;
        }
        return 0;
      })
    : [];

  return (
    <div className="fixed inset-0 z-50 flex items-center justify-center p-4 bg-black/40 backdrop-blur-sm animate-fadeIn">
      <div className="bg-[#f8f9fa] rounded-3xl border border-white/95 shadow-2xl w-full max-w-5xl max-h-[90vh] flex flex-col overflow-hidden">
        {/* ── Modal Header ── */}
        <div className="px-6 py-5 bg-white border-b border-gray-200/80 flex items-center justify-between shrink-0">
          <div className="flex items-center gap-3">
            <div className="w-10 h-10 rounded-2xl bg-emerald-100 text-emerald-700 flex items-center justify-center">
              <Layers className="w-5 h-5" />
            </div>
            <div>
              <div className="flex items-center gap-2 flex-wrap">
                <h2 className="text-base font-black text-gray-900 tracking-tight">
                  Candidate Prioritization & Comparative Ranking
                </h2>
                <span className="px-2 py-0.5 rounded-md bg-emerald-100 text-emerald-800 text-[10px] font-bold font-mono border border-emerald-200">
                  {response?.version || 'MIIS-1.1'}
                </span>
                <span className="px-2 py-0.5 rounded-full bg-emerald-50 text-emerald-800 border border-emerald-200 text-[11px] font-bold">
                  Target: {targetSymbol}
                </span>
              </div>
              <p className="text-xs text-gray-500">
                Exploratory MIIS ranking using calculated descriptors and supplied evidence. Missing modalities retain internal baseline values; scores are not measured potency.
              </p>
            </div>
          </div>

          <button
            onClick={onClose}
            className="p-2 rounded-xl text-gray-400 hover:text-gray-700 hover:bg-gray-100 transition-colors"
          >
            <X className="w-5 h-5" />
          </button>
        </div>

        {/* ── Content Area ── */}
        <div className="flex-1 overflow-y-auto p-6 space-y-6">
          {/* Top Ranked Candidate Spotlight */}
          {response?.top_candidate && (
            <div className="p-5 rounded-2xl bg-gradient-to-br from-emerald-950 via-emerald-900 to-teal-950 text-white shadow-lg border border-emerald-500/30 flex flex-col sm:flex-row sm:items-center justify-between gap-4">
              <div className="space-y-1">
                <div className="flex items-center gap-2">
                  <span className="px-2.5 py-0.5 rounded-md bg-emerald-500/30 text-emerald-200 border border-emerald-400/30 text-[10px] font-extrabold uppercase tracking-wider flex items-center gap-1">
                    <Award className="w-3 h-3 text-emerald-300" /> Highest heuristic score (ties possible)
                  </span>
                  <span className="text-xs text-emerald-200/80">
                    Heuristic confidence: {Math.round(response.top_candidate.confidence * 100)}%
                  </span>
                </div>
                <h3 className="text-lg font-bold tracking-tight text-white">
                  {response.top_candidate.compound_name}
                </h3>
                <p className="text-xs text-emerald-100/70 line-clamp-1 font-mono">
                  {response.top_candidate.compound_smiles}
                </p>
              </div>

              <div className="flex items-baseline gap-1 self-start sm:self-auto bg-white/10 px-4 py-2.5 rounded-2xl border border-white/15">
                <span className="text-3xl font-black font-mono text-emerald-300">
                  {response.top_candidate.score.toFixed(1)}
                </span>
                <span className="text-xs text-emerald-200/70 font-semibold">/ 100 MIIS</span>
              </div>
            </div>
          )}

          {/* Quick Add Form */}
          <form
            onSubmit={handleAddCandidate}
            className="p-4 rounded-2xl bg-white border border-gray-200/80 shadow-2xs flex flex-col sm:flex-row items-center gap-3"
          >
            <input
              type="text"
              placeholder="Candidate Name (e.g. Lead Molecule #4)"
              value={newName}
              onChange={(e) => setNewName(e.target.value)}
              className="w-full sm:w-1/3 px-3.5 py-2 text-xs bg-gray-50 border border-gray-200 rounded-xl focus:outline-none focus:bg-white focus:border-emerald-500"
            />
            <input
              type="text"
              placeholder="SMILES string…"
              value={newSmiles}
              onChange={(e) => setNewSmiles(e.target.value)}
              className="w-full sm:flex-1 px-3.5 py-2 text-xs bg-gray-50 border border-gray-200 rounded-xl focus:outline-none focus:bg-white focus:border-emerald-500 font-mono"
            />
            <button
              type="submit"
              disabled={loading || !newSmiles.trim()}
              className="px-4 py-2 rounded-xl text-xs font-semibold text-white bg-emerald-600 hover:bg-emerald-700 disabled:opacity-40 transition-all flex items-center gap-1.5 shrink-0 shadow-xs"
            >
              <Plus className="w-3.5 h-3.5" />
              <span>Add & Rank</span>
            </button>
          </form>

          {error && <p role="alert" className="text-red-700">{error}</p>}
          {/* Comparison Table */}
          <div className="rounded-2xl bg-white border border-gray-200/80 shadow-2xs overflow-hidden">
            {loading ? (
              <div className="py-16 text-center text-gray-400 text-xs flex flex-col items-center justify-center gap-2">
                <Loader2 className="w-6 h-6 animate-spin text-emerald-600" />
                <p className="font-semibold text-gray-700">Evaluating multi-modal MIIS scores…</p>
              </div>
            ) : sortedCandidates.length === 0 ? (
              <div className="py-12 text-center text-gray-400 text-xs">No candidates to rank.</div>
            ) : (
              <div className="overflow-x-auto">
                <table className="w-full text-left border-collapse">
                  <thead>
                    <tr className="bg-gray-50/80 border-b border-gray-200 text-[10px] font-bold text-gray-500 uppercase tracking-wider select-none">
                      <th className="py-3 px-4">Rank</th>
                      <th className="py-3 px-4">Candidate</th>
                      <th
                        onClick={() => handleSort('score')}
                        className="py-3 px-4 cursor-pointer hover:text-emerald-700"
                      >
                        <div className="flex items-center gap-1">
                          <span>MIIS Score</span>
                          <ArrowUpDown className="w-3 h-3 text-gray-400" />
                        </div>
                      </th>
                      <th
                        onClick={() => handleSort('confidence')}
                        className="py-3 px-4 cursor-pointer hover:text-emerald-700"
                      >
                        <div className="flex items-center gap-1">
                          <span>Heuristic confidence</span>
                          <ArrowUpDown className="w-3 h-3 text-gray-400" />
                        </div>
                      </th>
                      <th
                        onClick={() => handleSort('affinity_normalized')}
                        className="py-3 px-4 cursor-pointer hover:text-emerald-700"
                      >
                        <div className="flex items-center gap-1">
                          <span>Affinity</span>
                          <ArrowUpDown className="w-3 h-3 text-gray-400" />
                        </div>
                      </th>
                      <th
                        onClick={() => handleSort('docking_normalized')}
                        className="py-3 px-4 cursor-pointer hover:text-emerald-700"
                      >
                        <div className="flex items-center gap-1">
                          <span>Docking</span>
                          <ArrowUpDown className="w-3 h-3 text-gray-400" />
                        </div>
                      </th>
                      <th
                        onClick={() => handleSort('admet_normalized')}
                        className="py-3 px-4 cursor-pointer hover:text-emerald-700"
                      >
                        <div className="flex items-center gap-1">
                          <span>ADMET</span>
                          <ArrowUpDown className="w-3 h-3 text-gray-400" />
                        </div>
                      </th>
                      <th
                        onClick={() => handleSort('druglikeness_normalized')}
                        className="py-3 px-4 cursor-pointer hover:text-emerald-700"
                      >
                        <div className="flex items-center gap-1">
                          <span>Drug-likeness</span>
                          <ArrowUpDown className="w-3 h-3 text-gray-400" />
                        </div>
                      </th>
                      <th className="py-3 px-4">Priority Tier</th>
                    </tr>
                  </thead>
                  <tbody className="divide-y divide-gray-100 text-xs">
                    {sortedCandidates.map((cand, index) => (
                      <tr
                        key={cand.compound_smiles + ':' + index}
                        className={`hover:bg-gray-50/60 transition-colors ${
                          cand.rank === 1 ? 'bg-emerald-50/30' : ''
                        }`}
                      >
                        <td className="py-3.5 px-4 font-bold text-gray-900">
                          {cand.rank === 1 ? (
                            <span className="w-6 h-6 rounded-full bg-emerald-600 text-white flex items-center justify-center text-[11px] font-bold">
                              1
                            </span>
                          ) : (
                            <span className="text-gray-500 ml-1.5">{cand.rank}</span>
                          )}
                        </td>
                        <td className="py-3.5 px-4">
                          <p className="font-bold text-gray-900">{cand.compound_name}</p>
                          <p className="text-[10px] text-gray-400 font-mono truncate max-w-[200px]">
                            {cand.compound_smiles}
                          </p>
                        </td>
                        <td className="py-3.5 px-4">
                          <span className="font-mono font-extrabold text-sm text-emerald-800">
                            {cand.score.toFixed(1)}
                          </span>
                        </td>
                        <td className="py-3.5 px-4 font-mono font-medium text-gray-600">
                          {Math.round(cand.confidence * 100)}%
                        </td>
                        <td className="py-3.5 px-4 font-mono text-gray-700">
                          {['Inferred Baseline', 'Unevaluated'].includes(cand.details.components.binding_affinity.status) ? 'Not evaluated' : cand.affinity_normalized.toFixed(0)}
                        </td>
                        <td className="py-3.5 px-4 font-mono text-gray-700">
                          {['Inferred Baseline', 'Unevaluated'].includes(cand.details.components.docking_quality.status) ? 'Not evaluated' : cand.docking_normalized.toFixed(0)}
                        </td>
                        <td className="py-3.5 px-4 font-mono text-gray-700">
                          {['Inferred Baseline', 'Unevaluated'].includes(cand.details.components.admet_safety.status) ? 'Not evaluated' : cand.admet_normalized.toFixed(0)}
                        </td>
                        <td className="py-3.5 px-4 font-mono text-gray-700">
                          {cand.druglikeness_normalized.toFixed(0)}
                        </td>
                        <td className="py-3.5 px-4">
                          <span
                            className={`px-2.5 py-0.5 rounded-full text-[10px] font-extrabold border ${
                              cand.priority === 'HIGH'
                                ? 'bg-emerald-100 text-emerald-800 border-emerald-300'
                                : cand.priority === 'MODERATE'
                                ? 'bg-blue-100 text-blue-800 border-blue-300'
                                : cand.priority === 'LOW'
                                ? 'bg-amber-100 text-amber-800 border-amber-300'
                                : 'bg-red-100 text-red-800 border-red-300'
                            }`}
                          >
                            {cand.priority_label}
                          </span>
                        </td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            )}
          </div>
        </div>

        {/* ── Footer ── */}
        <div className="px-6 py-4 bg-white border-t border-gray-200/80 flex items-center justify-between text-xs text-gray-500 shrink-0">
          <span>{response?.disclaimer}</span>
          <button
            onClick={onClose}
            className="px-4 py-2 rounded-xl text-xs font-semibold text-gray-700 bg-gray-100 hover:bg-gray-200 transition-colors"
          >
            Close
          </button>
        </div>
      </div>
    </div>
  );
};

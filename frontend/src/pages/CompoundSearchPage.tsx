import React, { useEffect, useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { Search, Copy, CheckCircle2, Atom, FlaskConical } from 'lucide-react';
import apiClient from '@/services/apiClient';
import { AnalysisProgressPanel, AnalysisStage, AnalysisStatus } from '@/components/ui/AnalysisProgressPanel';
import { MolViewer } from '@/components/ui/MolViewer';

export const CompoundSearchPage: React.FC = () => {
  const { smilesInput, setSmilesInput } = useAppStore();
  const [query, setQuery] = useState('');
  const [compoundData, setCompoundData] = useState<any>(null);
  const [copied, setCopied] = useState(false);

  const [status, setStatus] = useState<AnalysisStatus>('idle');
  const [stages, setStages] = useState<AnalysisStage[]>([
    { id: '1', label: 'Querying PubChem REST database', completed: false, active: false },
    { id: '2', label: 'Parsing canonical SMILES structure', completed: false, active: false },
    { id: '3', label: 'Calculating RDKit physicochemical descriptors', completed: false, active: false },
    { id: '4', label: 'Populating compound metadata', completed: false, active: false },
  ]);
  const [elapsed, setElapsed] = useState(0);
  const [resultsCount, setResultsCount] = useState(0);
  const [errorMessage, setErrorMessage] = useState('');

  useEffect(() => {
    if (smilesInput) setQuery(smilesInput);
  }, [smilesInput]);

  const handleSearch = async (e: React.FormEvent) => {
    e.preventDefault();
    if (!query.trim()) return;

    setStatus('pressed');
    setTimeout(() => setStatus('running'), 150);
    setErrorMessage('');
    const startTime = performance.now();
    setStages((prev) => prev.map((s) => ({ ...s, completed: false, active: false })));

    try {
      setStages((prev) => prev.map((s, idx) => ({ ...s, active: idx === 0 })));
      await new Promise((r) => setTimeout(r, 200));

      let resData: any = null;
      let canonicalSmiles = query.trim();

      if (query.length > 5 && query.includes('=')) {
        setStages((prev) => prev.map((s, idx) => ({ ...s, active: idx === 1, completed: idx < 1 })));
        const res = await apiClient.post('/analyze', { smiles: canonicalSmiles });
        resData = res;
      } else {
        const pubchemRes: any = await apiClient.get(`/compound?query=${encodeURIComponent(query.trim())}`);
        if (pubchemRes && pubchemRes.smiles) {
          canonicalSmiles = pubchemRes.smiles;
          setStages((prev) => prev.map((s, idx) => ({ ...s, active: idx === 2, completed: idx < 2 })));
          const analyzeRes = await apiClient.post('/analyze', { smiles: canonicalSmiles });
          resData = { ...analyzeRes, pubchem: pubchemRes };
        } else {
          throw new Error('Compound name not resolved in biological databases');
        }
      }

      setStages((prev) => prev.map((s, idx) => ({ ...s, active: idx === 3, completed: idx < 3 })));
      await new Promise((r) => setTimeout(r, 200));

      const hasCoreData = resData && resData.smiles && resData.descriptors && resData.descriptors.mw;
      if (!hasCoreData) {
        throw new Error('Analysis completed but essential scientific descriptors are missing.');
      }

      setCompoundData(resData);
      setSmilesInput(canonicalSmiles);

      const totalElapsed = (performance.now() - startTime) / 1000;
      setElapsed(totalElapsed);
      setResultsCount(resData?.descriptors ? Object.keys(resData.descriptors).length : 12);
      setStages((prev) => prev.map((s) => ({ ...s, completed: true, active: false })));
      setStatus('success');
    } catch (err: any) {
      setErrorMessage(err?.response?.data?.error || err?.message || 'Failed to resolve compound.');
      setStatus('error');
    }
  };

  const handleCopy = () => {
    if (compoundData?.smiles) {
      navigator.clipboard.writeText(compoundData.smiles);
      setCopied(true);
      setTimeout(() => setCopied(false), 2000);
    }
  };

  const desc = compoundData?.descriptors || {};
  const pub = compoundData?.pubchem || {};

  return (
    <div className="space-y-6">
      {/* Page Header */}
      <div>
        <h2 className="text-lg font-semibold text-gray-900">Compound Search</h2>
        <p className="text-xs text-gray-500 mt-0.5">
          Resolve small-molecule identifiers by SMILES or IUPAC name.
        </p>
      </div>

      {/* Search Form */}
      <div className="workspace-panel p-5">
        <form onSubmit={handleSearch} className="space-y-4">
          <div className="flex gap-3">
            <div className="relative flex-1">
              <Search className="w-4 h-4 text-gray-400 absolute left-3.5 top-1/2 -translate-y-1/2" />
              <input
                type="text"
                value={query}
                onChange={(e) => setQuery(e.target.value)}
                placeholder="Enter SMILES or compound name..."
                className="w-full bg-gray-50/80 border border-[rgba(0,0,0,0.08)] rounded-lg pl-10 pr-3.5 py-2.5 text-sm text-gray-900 placeholder-gray-400 focus:outline-none focus:bg-white focus:border-emerald-500 focus:ring-1 focus:ring-emerald-500/20 font-sans transition-all"
              />
            </div>
            <button
              type="submit"
              disabled={status === 'running' || !query.trim()}
              className="px-6 py-2.5 bg-emerald-600 hover:bg-emerald-700 disabled:opacity-50 text-white text-sm font-medium rounded-lg shadow-sm transition-colors"
            >
              {status === 'running' ? 'Resolving…' : 'Search'}
            </button>
          </div>

          <AnalysisProgressPanel
            status={status}
            stages={stages}
            elapsedSeconds={elapsed}
            resultsCount={resultsCount}
            errorMessage={errorMessage}
            onRetry={() => handleSearch({ preventDefault: () => {} } as any)}
          />
        </form>
      </div>

      {/* Results */}
      {compoundData && (
        <div className="space-y-6">
          {/* Dual Structure Viewers — 2D and 3D in Equal Size Side-by-Side */}
          <section className="grid grid-cols-1 lg:grid-cols-2 gap-4">
            {/* 2D Structure Card */}
            <div className="workspace-panel flex flex-col h-[440px] sm:h-[480px]">
              <div className="px-4 py-3 border-b border-gray-100 flex items-center justify-between">
                <div className="flex items-center gap-2">
                  <Atom className="w-4 h-4 text-emerald-600 stroke-[1.5]" />
                  <h3 className="text-sm font-semibold text-gray-900">2D Chemical Structure</h3>
                </div>
                <span className="text-[10px] text-gray-400 font-mono">2D Topology</span>
              </div>
              <div className="flex-1 flex items-center justify-center p-4 sm:p-6 bg-white/70 overflow-hidden">
                {compoundData.svg2d ? (
                  <div
                    className="w-full h-full flex items-center justify-center [&>svg]:max-h-[380px] [&>svg]:h-full [&>svg]:w-full [&>svg]:scale-135 [&>svg]:origin-center drop-shadow-xs transition-transform"
                    dangerouslySetInnerHTML={{ __html: compoundData.svg2d }}
                  />
                ) : (
                  <p className="text-xs text-gray-400 italic">2D structure not available</p>
                )}
              </div>
              <div className="px-4 py-2 bg-gray-50/70 border-t border-gray-100 flex items-center justify-between text-xs">
                <span className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide">SMILES</span>
                <div className="flex items-center gap-2 max-w-[80%]">
                  <span className="font-mono text-[11px] text-emerald-700 truncate">
                    {compoundData.smiles}
                  </span>
                  <button
                    onClick={handleCopy}
                    className="flex items-center gap-1 text-[11px] text-gray-400 hover:text-gray-700 transition-colors shrink-0"
                    title="Copy SMILES"
                  >
                    {copied ? (
                      <CheckCircle2 className="w-3.5 h-3.5 text-emerald-600" />
                    ) : (
                      <Copy className="w-3.5 h-3.5" />
                    )}
                  </button>
                </div>
              </div>
            </div>

            {/* 3D Conformer Card */}
            <div className="workspace-panel flex flex-col h-[440px] sm:h-[480px]">
              <div className="px-4 py-3 border-b border-gray-100 flex items-center justify-between">
                <div className="flex items-center gap-2">
                  <Atom className="w-4 h-4 text-emerald-600 stroke-[1.5]" />
                  <h3 className="text-sm font-semibold text-gray-900">3D Molecular Conformer</h3>
                </div>
                <span className="text-[10px] text-gray-400 font-mono">MMFF94 3D</span>
              </div>
              <div className="flex-1 overflow-hidden">
                <MolViewer
                  sdfData={compoundData.mblock || compoundData.sdf || compoundData.pubchem?.sdf}
                  height="100%"
                />
              </div>
              <div className="px-4 py-2 bg-gray-50/70 border-t border-gray-100 flex items-center justify-between text-xs text-gray-400">
                <span className="text-[10px] font-semibold uppercase tracking-wide">Viewer</span>
                <span className="text-[11px]">Interactive 3D Orbit & Zoom</span>
              </div>
            </div>
          </section>

          {/* Compound Descriptors Card */}
          <section className="workspace-panel p-5 space-y-4">
            <div className="flex items-center justify-between pb-2 border-b border-gray-100">
              <div className="flex items-center gap-2">
                <FlaskConical className="w-4 h-4 text-emerald-600 stroke-[1.5]" />
                <h3 className="text-base font-bold text-gray-900">
                  {compoundData.name || 'Resolved Compound'} — Descriptors & Properties
                </h3>
              </div>
              {pub.formula && (
                <span className="px-2.5 py-1 bg-gray-100 text-gray-700 rounded-md text-xs font-mono font-semibold">
                  {pub.formula}
                </span>
              )}
            </div>

            <div className="grid grid-cols-2 md:grid-cols-4 gap-4">
              {[
                { label: 'Formula', value: pub.formula || desc.formula || '—' },
                { label: 'PubChem CID', value: pub.cid || '—' },
                { label: 'Molecular Weight', value: desc.mw ? `${Number(desc.mw).toFixed(2)} Da` : '—' },
                { label: 'LogP (Lipophilicity)', value: desc.logp != null ? Number(desc.logp).toFixed(2) : '—' },
                { label: 'TPSA', value: desc.tpsa ? `${Number(desc.tpsa).toFixed(1)} Å²` : '—' },
                { label: 'H-Bond Donors', value: desc.hbd ?? '—' },
                { label: 'H-Bond Acceptors', value: desc.hba ?? '—' },
                { label: 'Rotatable Bonds', value: desc.rot_bonds ?? '—' },
                { label: 'Fraction CSP3', value: desc.fsp3 != null ? Number(desc.fsp3).toFixed(2) : '—' },
                { label: 'QED Drug-likeness', value: desc.qed != null ? Number(desc.qed).toFixed(2) : '—' },
                { label: 'Heavy Atom Count', value: desc.heavy_atoms ?? '—' },
                { label: 'Ring Count', value: desc.rings ?? '—' },
              ].map(({ label, value }) => (
                <div key={label} className="p-3 bg-gray-50/70 border border-gray-100 rounded-lg">
                  <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide">{label}</p>
                  <p className="text-sm font-semibold text-gray-900 mt-1 font-mono">{String(value)}</p>
                </div>
              ))}
            </div>
          </section>
        </div>
      )}
    </div>
  );
};

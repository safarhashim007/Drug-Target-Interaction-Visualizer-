import React, { useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { Search, Copy, CheckCircle2 } from 'lucide-react';
import apiClient from '@/services/apiClient';
import { AnalysisProgressPanel, AnalysisStage, AnalysisStatus } from '@/components/ui/AnalysisProgressPanel';
import { MolViewer } from '@/components/ui/MolViewer';

export const CompoundSearchPage: React.FC = () => {
  const { smilesInput, setSmilesInput } = useAppStore();
  const [query, setQuery] = useState(smilesInput);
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
      setTimeout(() => setCopied(false), 1500);
    }
  };

  const desc = compoundData?.descriptors || {};
  const pub = compoundData?.pubchem || {};

  return (
    <div className="space-y-8">
      {/* Page Header */}
      <div>
        <h2 className="text-lg font-semibold text-gray-900">Compound Search</h2>
        <p className="text-sm text-gray-500 mt-0.5">
          Resolve small-molecule identifiers by SMILES or IUPAC name.
        </p>
      </div>

      {/* Search Form */}
      <div className="bg-white rounded-xl border border-gray-200/70 p-5">
        <form onSubmit={handleSearch} className="space-y-4">
          <div className="flex gap-3">
            <div className="relative flex-1">
              <Search className="w-4 h-4 text-gray-400 absolute left-3.5 top-1/2 -translate-y-1/2" />
              <input
                type="text"
                value={query}
                onChange={(e) => setQuery(e.target.value)}
                placeholder="Enter SMILES or compound name (e.g. Aspirin, Ibuprofen)..."
                className="w-full bg-[#f8f9fa] border border-gray-200 rounded-lg pl-10 pr-3.5 py-2.5 text-sm text-gray-900 placeholder-gray-400 focus:outline-none focus:bg-white focus:border-emerald-500 font-mono"
              />
            </div>
            <button
              type="submit"
              disabled={status === 'running' || !query.trim()}
              className="px-5 py-2.5 bg-emerald-700 hover:bg-emerald-800 disabled:opacity-50 text-white text-sm font-medium rounded-lg transition-colors"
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
          {/* Compound Identity */}
          <section>
            <h3 className="text-sm font-semibold text-gray-900 mb-4">
              {compoundData.name || 'Compound'} — Resolved
            </h3>

            <div className="grid grid-cols-1 lg:grid-cols-3 gap-6">
              {/* Properties */}
              <div className="lg:col-span-2 bg-white rounded-xl border border-gray-200/70 overflow-hidden">
                <div className="grid grid-cols-2 divide-x divide-y divide-gray-100">
                  {[
                    { label: 'Formula', value: pub.formula || desc.formula || '—' },
                    { label: 'PubChem CID', value: pub.cid || '—' },
                    { label: 'Molecular Weight', value: desc.mw ? `${desc.mw} Da` : '—' },
                    { label: 'LogP', value: desc.logp ?? '—' },
                    { label: 'TPSA', value: desc.tpsa ? `${desc.tpsa} Å²` : '—' },
                    { label: 'H-Bond Donors', value: desc.hbd ?? '—' },
                    { label: 'H-Bond Acceptors', value: desc.hba ?? '—' },
                    { label: 'Rotatable Bonds', value: desc.rot_bonds ?? '—' },
                  ].map(({ label, value }) => (
                    <div key={label} className="px-4 py-3">
                      <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide">{label}</p>
                      <p className="text-sm font-semibold text-gray-900 mt-0.5 font-mono">{String(value)}</p>
                    </div>
                  ))}
                </div>

                {/* SMILES */}
                <div className="px-4 py-3 border-t border-gray-100">
                  <div className="flex items-center justify-between mb-1">
                    <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide">SMILES</p>
                    <button
                      onClick={handleCopy}
                      className="flex items-center gap-1 text-[11px] text-gray-400 hover:text-gray-700 transition-colors"
                    >
                      {copied ? (
                        <><CheckCircle2 className="w-3.5 h-3.5 text-emerald-600" /> Copied</>
                      ) : (
                        <><Copy className="w-3.5 h-3.5" /> Copy</>
                      )}
                    </button>
                  </div>
                  <p className="text-xs font-mono text-emerald-700 break-all leading-relaxed">
                    {compoundData.smiles}
                  </p>
                </div>
              </div>

              {/* 2D Structure */}
              <div className="bg-white rounded-xl border border-gray-200/70 flex flex-col">
                <div className="px-4 pt-4 pb-2">
                  <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide">2D Structure</p>
                </div>
                <div className="flex-1 flex items-center justify-center p-3 min-h-[200px]">
                  {compoundData.svg2d ? (
                    <div
                      className="w-full h-full max-h-[200px] flex items-center justify-center"
                      dangerouslySetInnerHTML={{ __html: compoundData.svg2d }}
                    />
                  ) : (
                    <p className="text-xs text-gray-400 italic">Not available</p>
                  )}
                </div>
              </div>
            </div>
          </section>

          {/* 3D Conformer */}
          {(compoundData.mblock || compoundData.sdf) && (
            <section>
              <h3 className="text-sm font-semibold text-gray-900 mb-3">3D Conformer</h3>
              <div className="bg-white rounded-xl border border-gray-200/70 overflow-hidden">
                <MolViewer
                  sdfData={compoundData.mblock || compoundData.sdf}
                  height="240px"
                />
              </div>
            </section>
          )}
        </div>
      )}
    </div>
  );
};

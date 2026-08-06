import React, { useState } from 'react';
import { Card } from '@/components/ui/Card';
import { useAppStore } from '@/store/useAppStore';
import { Search, Copy } from 'lucide-react';
import apiClient from '@/services/apiClient';
import { AnalysisProgressPanel, AnalysisStage, AnalysisStatus } from '@/components/ui/AnalysisProgressPanel';

export const CompoundSearchPage: React.FC = () => {
  const { smilesInput, setSmilesInput } = useAppStore();
  const [query, setQuery] = useState(smilesInput);
  const [compoundData, setCompoundData] = useState<any>(null);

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
      // Stage 1
      setStages((prev) => prev.map((s, idx) => ({ ...s, active: idx === 0 })));
      await new Promise((r) => setTimeout(r, 200));

      let resData: any = null;
      let canonicalSmiles = query.trim();

      if (query.length > 5 && query.includes('=')) {
        // Direct SMILES search
        setStages((prev) => prev.map((s, idx) => ({ ...s, active: idx === 1, completed: idx < 1 })));
        const res = await apiClient.post('/analyze', { smiles: canonicalSmiles });
        resData = res;
      } else {
        // Name lookup via PubChem
        const pubchemRes: any = await apiClient.get(`/compound?q=${encodeURIComponent(query.trim())}`);
        if (pubchemRes && pubchemRes.smiles) {
          canonicalSmiles = pubchemRes.smiles;
          setStages((prev) => prev.map((s, idx) => ({ ...s, active: idx === 2, completed: idx < 2 })));
          const analyzeRes = await apiClient.post('/analyze', { smiles: canonicalSmiles });
          resData = { ...analyzeRes, pubchem: pubchemRes };
        } else {
          throw new Error('Compound name not resolved in biological databases');
        }
      }

      // Final Stage
      setStages((prev) => prev.map((s, idx) => ({ ...s, active: idx === 3, completed: idx < 3 })));
      await new Promise((r) => setTimeout(r, 200));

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

  return (
    <div className="space-y-6">
      <div>
        <h2 className="text-base font-bold text-gray-900 tracking-tight">Compound Resolution & Search</h2>
        <p className="text-[11px] text-gray-500 mt-0.5">
          Resolve small-molecule identifiers, 2D structures, and RDKit descriptors by SMILES or IUPAC name.
        </p>
      </div>

      <Card>
        <form onSubmit={handleSearch} className="space-y-4">
          <div className="flex gap-3">
            <div className="relative flex-1">
              <Search className="w-4 h-4 text-gray-400 absolute left-3.5 top-1/2 -translate-y-1/2" />
              <input
                type="text"
                value={query}
                onChange={(e) => setQuery(e.target.value)}
                placeholder="Enter SMILES (e.g. CC(=O)OC1=CC=CC=C1C(=O)O) or Name (Aspirin)..."
                className="w-full bg-[#f3f4f6] border border-gray-200 rounded-lg pl-10 pr-3.5 py-2 text-xs text-gray-900 placeholder-gray-400 focus:outline-none focus:bg-white focus:border-emerald-600 focus:ring-1 focus:ring-emerald-600/30 font-mono"
              />
            </div>
            <button
              type="submit"
              disabled={status === 'running' || !query.trim()}
              className="px-4 py-2 bg-[#047857] hover:bg-[#046c4e] disabled:opacity-50 text-white text-xs font-semibold rounded-lg shadow-xs transition-all active:scale-[0.98]"
            >
              {status === 'running' ? 'Resolving…' : 'Resolve Compound'}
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
      </Card>

      {compoundData && (
        <div className="grid grid-cols-1 md:grid-cols-2 gap-6">
          <Card title="Chemical Identifiers" subtitle="Resolved canonical SMILES and PubChem record">
            <div className="space-y-3 font-mono text-xs">
              <div>
                <p className="text-gray-500 text-[10px] uppercase font-semibold">SMILES String</p>
                <div className="p-3 bg-[#f3f4f6] border border-gray-200 rounded-lg break-all text-[#059669] font-semibold mt-1 flex justify-between items-center">
                  <span>{compoundData.smiles}</span>
                  <button
                    onClick={() => navigator.clipboard.writeText(compoundData.smiles)}
                    className="p-1 hover:bg-gray-200 rounded text-gray-500 hover:text-gray-800"
                  >
                    <Copy className="w-3.5 h-3.5" />
                  </button>
                </div>
              </div>
              {compoundData.pubchem && (
                <div className="grid grid-cols-2 gap-3 pt-2">
                  <div className="p-3 bg-[#f3f4f6] border border-gray-200 rounded-lg">
                    <p className="text-gray-500 text-[10px] uppercase font-semibold">PubChem CID</p>
                    <p className="text-gray-900 font-bold text-sm mt-0.5">{compoundData.pubchem.cid}</p>
                  </div>
                  <div className="p-3 bg-[#f3f4f6] border border-gray-200 rounded-lg">
                    <p className="text-gray-500 text-[10px] uppercase font-semibold">Formula</p>
                    <p className="text-gray-900 font-bold text-sm mt-0.5">{compoundData.pubchem.formula}</p>
                  </div>
                </div>
              )}
            </div>
          </Card>

          <Card title="Physicochemical Descriptors" subtitle="Calculated via RDKit engine">
            <div className="grid grid-cols-2 sm:grid-cols-3 gap-3 font-mono text-xs">
              <div className="p-3 bg-[#f3f4f6] border border-gray-200 rounded-lg">
                <p className="text-gray-500 text-[10px] uppercase font-semibold">MW (Da)</p>
                <p className="text-gray-900 font-bold text-base mt-1">{compoundData.descriptors?.mw || '-'}</p>
              </div>
              <div className="p-3 bg-[#f3f4f6] border border-gray-200 rounded-lg">
                <p className="text-gray-500 text-[10px] uppercase font-semibold">LogP</p>
                <p className="text-gray-900 font-bold text-base mt-1">{compoundData.descriptors?.logp || '-'}</p>
              </div>
              <div className="p-3 bg-[#f3f4f6] border border-gray-200 rounded-lg">
                <p className="text-gray-500 text-[10px] uppercase font-semibold">TPSA (Å²)</p>
                <p className="text-gray-900 font-bold text-base mt-1">{compoundData.descriptors?.tpsa || '-'}</p>
              </div>
              <div className="p-3 bg-[#f3f4f6] border border-gray-200 rounded-lg">
                <p className="text-gray-500 text-[10px] uppercase font-semibold">H-Donors</p>
                <p className="text-gray-900 font-bold text-base mt-1">{compoundData.descriptors?.hbd ?? '-'}</p>
              </div>
              <div className="p-3 bg-[#f3f4f6] border border-gray-200 rounded-lg">
                <p className="text-gray-500 text-[10px] uppercase font-semibold">H-Acceptors</p>
                <p className="text-gray-900 font-bold text-base mt-1">{compoundData.descriptors?.hba ?? '-'}</p>
              </div>
              <div className="p-3 bg-[#f3f4f6] border border-gray-200 rounded-lg">
                <p className="text-gray-500 text-[10px] uppercase font-semibold">Rot. Bonds</p>
                <p className="text-gray-900 font-bold text-base mt-1">{compoundData.descriptors?.rot_bonds ?? '-'}</p>
              </div>
            </div>
          </Card>
        </div>
      )}
    </div>
  );
};

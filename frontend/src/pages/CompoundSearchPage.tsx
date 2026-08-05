import React, { useState } from 'react';
import { Card } from '@/components/ui/Card';
import { useAppStore } from '@/store/useAppStore';
import { Search, Database, FileCode, CheckCircle2, Copy } from 'lucide-react';
import apiClient from '@/services/apiClient';

export const CompoundSearchPage: React.FC = () => {
  const { smilesInput, setSmilesInput } = useAppStore();
  const [query, setQuery] = useState(smilesInput);
  const [loading, setLoading] = useState(false);
  const [compoundData, setCompoundData] = useState<any>(null);
  const [error, setError] = useState<string | null>(null);

  const handleSearch = async (e: React.FormEvent) => {
    e.preventDefault();
    if (!query.trim()) return;

    setLoading(true);
    setError(null);
    try {
      if (query.length > 5 && query.includes('=')) {
        // Direct SMILES search via analyze endpoint
        const res = await apiClient.post('/analyze', { smiles: query.trim() });
        setCompoundData(res);
        setSmilesInput(query.trim());
      } else {
        // Name lookup via PubChem proxy endpoint
        const pubchemRes: any = await apiClient.get(`/compound?q=${encodeURIComponent(query.trim())}`);
        if (pubchemRes && pubchemRes.smiles) {
          const analyzeRes = await apiClient.post('/analyze', { smiles: pubchemRes.smiles });
          setCompoundData({ ...analyzeRes, pubchem: pubchemRes });
          setSmilesInput(pubchemRes.smiles);
        } else {
          setError('Compound not found in database');
        }
      }
    } catch (err: any) {
      setError(err.message || 'Failed to resolve compound');
    } finally {
      setLoading(false);
    }
  };

  return (
    <div className="space-y-6">
      <div>
        <h2 className="text-xl font-bold text-white tracking-tight">Compound Search & Resolution</h2>
        <p className="text-xs text-gray-400 mt-1">
          Search small molecules by SMILES string, PubChem CID, or DrugBank name.
        </p>
      </div>

      <Card>
        <form onSubmit={handleSearch} className="flex gap-3">
          <div className="relative flex-1">
            <Search className="w-4 h-4 text-gray-400 absolute left-3 top-1/2 -translate-y-1/2" />
            <input
              type="text"
              value={query}
              onChange={(e) => setQuery(e.target.value)}
              placeholder="Enter SMILES (e.g. CC(=O)OC1=CC=CC=C1C(=O)O) or Name (Aspirin)..."
              className="w-full bg-[#090d16] border border-[#1f293d] rounded-lg pl-9 pr-3 py-2 text-sm text-gray-200 placeholder-gray-500 focus:outline-none focus:border-blue-500 font-mono"
            />
          </div>
          <button
            type="submit"
            disabled={loading}
            className="px-5 py-2 bg-blue-600 hover:bg-blue-500 disabled:opacity-50 text-white text-xs font-semibold rounded-lg shadow-sm transition-colors"
          >
            {loading ? 'Searching...' : 'Resolve Compound'}
          </button>
        </form>
        {error && <p className="text-xs text-red-400 mt-2">{error}</p>}
      </Card>

      {compoundData && (
        <div className="grid grid-cols-1 md:grid-cols-2 gap-6">
          <Card title="Chemical Identifiers" subtitle="Resolved SMILES and PubChem metadata">
            <div className="space-y-3 font-mono text-xs">
              <div>
                <p className="text-gray-500 text-[10px]">SMILES String</p>
                <div className="p-2.5 bg-[#090d16] border border-[#1f293d] rounded-lg break-all text-blue-400 mt-1 flex justify-between items-center">
                  <span>{compoundData.smiles}</span>
                  <button onClick={() => navigator.clipboard.writeText(compoundData.smiles)} className="p-1 hover:bg-gray-800 rounded">
                    <Copy className="w-3.5 h-3.5 text-gray-400" />
                  </button>
                </div>
              </div>
              {compoundData.pubchem && (
                <>
                  <div className="grid grid-cols-2 gap-2">
                    <div>
                      <p className="text-gray-500 text-[10px]">PubChem CID</p>
                      <p className="text-gray-200 mt-0.5">{compoundData.pubchem.cid}</p>
                    </div>
                    <div>
                      <p className="text-gray-500 text-[10px]">Formula</p>
                      <p className="text-gray-200 mt-0.5">{compoundData.pubchem.formula}</p>
                    </div>
                  </div>
                </>
              )}
            </div>
          </Card>

          <Card title="Physicochemical Descriptors" subtitle="Calculated via RDKit engine">
            <div className="grid grid-cols-2 sm:grid-cols-3 gap-3 font-mono text-xs">
              <div className="p-3 bg-[#090d16] border border-[#1f293d] rounded-lg">
                <p className="text-gray-500 text-[10px]">MW (Da)</p>
                <p className="text-white font-bold text-base mt-1">{compoundData.descriptors?.mw || '-'}</p>
              </div>
              <div className="p-3 bg-[#090d16] border border-[#1f293d] rounded-lg">
                <p className="text-gray-500 text-[10px]">LogP</p>
                <p className="text-white font-bold text-base mt-1">{compoundData.descriptors?.logp || '-'}</p>
              </div>
              <div className="p-3 bg-[#090d16] border border-[#1f293d] rounded-lg">
                <p className="text-gray-500 text-[10px]">TPSA (Å²)</p>
                <p className="text-white font-bold text-base mt-1">{compoundData.descriptors?.tpsa || '-'}</p>
              </div>
              <div className="p-3 bg-[#090d16] border border-[#1f293d] rounded-lg">
                <p className="text-gray-500 text-[10px]">H-Donors</p>
                <p className="text-white font-bold text-base mt-1">{compoundData.descriptors?.hbd ?? '-'}</p>
              </div>
              <div className="p-3 bg-[#090d16] border border-[#1f293d] rounded-lg">
                <p className="text-gray-500 text-[10px]">H-Acceptors</p>
                <p className="text-white font-bold text-base mt-1">{compoundData.descriptors?.hba ?? '-'}</p>
              </div>
              <div className="p-3 bg-[#090d16] border border-[#1f293d] rounded-lg">
                <p className="text-gray-500 text-[10px]">Rot. Bonds</p>
                <p className="text-white font-bold text-base mt-1">{compoundData.descriptors?.rot_bonds ?? '-'}</p>
              </div>
            </div>
          </Card>
        </div>
      )}
    </div>
  );
};

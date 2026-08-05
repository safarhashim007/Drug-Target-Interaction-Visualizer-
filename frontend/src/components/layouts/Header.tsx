import React, { useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { Search, Sparkles, SlidersHorizontal, Database } from 'lucide-react';

export const Header: React.FC = () => {
  const { smilesInput, targetInput, setSmilesInput, setTargetInput, addRecentSearch } = useAppStore();
  const [localSmiles, setLocalSmiles] = useState(smilesInput);
  const [localTarget, setLocalTarget] = useState(targetInput);

  const handleApply = (e: React.FormEvent) => {
    e.preventDefault();
    if (localSmiles.trim()) {
      setSmilesInput(localSmiles.trim());
      addRecentSearch(localSmiles.trim());
    }
    if (localTarget.trim()) {
      setTargetInput(localTarget.trim().toUpperCase());
    }
  };

  return (
    <header className="h-16 bg-[#0d1322]/80 backdrop-blur-md border-b border-[#1f293d] px-6 flex items-center justify-between sticky top-0 z-30">
      <form onSubmit={handleApply} className="flex items-center gap-3 flex-1 max-w-3xl">
        <div className="relative flex-1">
          <Search className="w-4 h-4 text-gray-400 absolute left-3 top-1/2 -translate-y-1/2" />
          <input
            type="text"
            value={localSmiles}
            onChange={(e) => setLocalSmiles(e.target.value)}
            placeholder="Enter SMILES or Compound Name (e.g. Aspirin)..."
            className="w-full bg-[#111827] border border-[#1f293d] rounded-lg pl-9 pr-3 py-1.5 text-xs text-gray-200 placeholder-gray-500 focus:outline-none focus:border-blue-500 font-mono transition-colors"
          />
        </div>

        <div className="relative w-40">
          <Database className="w-3.5 h-3.5 text-gray-400 absolute left-2.5 top-1/2 -translate-y-1/2" />
          <input
            type="text"
            value={localTarget}
            onChange={(e) => setLocalTarget(e.target.value)}
            placeholder="Target Symbol (EGFR)"
            className="w-full bg-[#111827] border border-[#1f293d] rounded-lg pl-8 pr-3 py-1.5 text-xs text-gray-200 placeholder-gray-500 focus:outline-none focus:border-blue-500 font-mono transition-colors"
          />
        </div>

        <button
          type="submit"
          className="px-3.5 py-1.5 bg-blue-600 hover:bg-blue-500 text-white rounded-lg text-xs font-semibold flex items-center gap-1.5 transition-colors shadow-sm shadow-blue-600/30"
        >
          <Sparkles className="w-3.5 h-3.5" />
          <span>Analyze</span>
        </button>
      </form>

      <div className="flex items-center gap-2">
        <span className="px-2.5 py-1 rounded-full text-[11px] font-semibold bg-emerald-500/10 border border-emerald-500/30 text-emerald-400">
          v3.7 / v4.0 REST APIs
        </span>
      </div>
    </header>
  );
};

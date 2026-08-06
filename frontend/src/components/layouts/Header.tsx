import React, { useState } from 'react';
import { useAppStore } from '@/store/useAppStore';
import { Search, Sparkles, Database } from 'lucide-react';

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
    <header className="h-14 bg-[#0d121f]/90 backdrop-blur-md border-b border-white/10 px-6 flex items-center justify-between sticky top-0 z-30 select-none">
      <form onSubmit={handleApply} className="flex items-center gap-3 flex-1 max-w-2xl">
        <div className="relative flex-1">
          <Search className="w-3.5 h-3.5 text-gray-400 absolute left-3 top-1/2 -translate-y-1/2" />
          <input
            type="text"
            value={localSmiles}
            onChange={(e) => setLocalSmiles(e.target.value)}
            placeholder="Enter SMILES or Compound Name (e.g. Aspirin)..."
            className="w-full bg-[#141b2d] border border-white/10 rounded-xl pl-9 pr-3 py-1.5 text-xs text-gray-200 placeholder-gray-400 focus:outline-none focus:border-blue-500 font-mono transition-colors"
          />
        </div>

        <div className="relative w-36">
          <Database className="w-3 h-3 text-gray-400 absolute left-2.5 top-1/2 -translate-y-1/2" />
          <input
            type="text"
            value={localTarget}
            onChange={(e) => setLocalTarget(e.target.value)}
            placeholder="Target (EGFR)"
            className="w-full bg-[#141b2d] border border-white/10 rounded-xl pl-7 pr-3 py-1.5 text-xs text-gray-200 placeholder-gray-400 focus:outline-none focus:border-indigo-500 font-mono uppercase transition-colors"
          />
        </div>

        <button
          type="submit"
          className="px-3.5 py-1.5 bg-blue-600 hover:bg-blue-500 text-white rounded-xl text-xs font-semibold flex items-center gap-1.5 transition-colors shadow-sm active:scale-[0.98]"
        >
          <Sparkles className="w-3.5 h-3.5" />
          <span>Apply</span>
        </button>
      </form>

      <div className="flex items-center gap-2">
        <span className="px-2.5 py-1 rounded-lg text-[10px] font-mono font-medium bg-white/[0.04] border border-white/10 text-gray-300">
          v1.0.0 GA Platform
        </span>
      </div>
    </header>
  );
};

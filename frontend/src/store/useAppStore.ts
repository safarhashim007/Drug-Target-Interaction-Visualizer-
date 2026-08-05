import { create } from 'zustand';
import { persist } from 'zustand/middleware';

interface AppState {
  theme: 'dark' | 'light';
  smilesInput: string;
  targetInput: string;
  recentSearches: string[];
  setSmilesInput: (smiles: string) => void;
  setTargetInput: (target: string) => void;
  addRecentSearch: (query: string) => void;
  toggleTheme: () => void;
}

export const useAppStore = create<AppState>()(
  persist(
    (set) => ({
      theme: 'dark',
      smilesInput: 'CC(=O)OC1=CC=CC=C1C(=O)O', // Default Aspirin
      targetInput: 'EGFR',
      recentSearches: ['Aspirin', 'Ibuprofen', 'CC(=O)OC1=CC=CC=C1C(=O)O'],
      setSmilesInput: (smiles) => set({ smilesInput: smiles }),
      setTargetInput: (target) => set({ targetInput: target }),
      addRecentSearch: (query) =>
        set((state) => ({
          recentSearches: [query, ...state.recentSearches.filter((s) => s !== query)].slice(0, 8),
        })),
      toggleTheme: () =>
        set((state) => ({ theme: state.theme === 'dark' ? 'light' : 'dark' })),
    }),
    {
      name: 'dtiv-app-state',
    }
  )
);

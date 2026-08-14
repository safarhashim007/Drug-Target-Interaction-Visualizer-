import { create } from 'zustand';
import { persist } from 'zustand/middleware';
import { ReportState, ResearchReportData } from '@/types/api';
import { generateResearchReport } from '@/services/reportService';

interface AppState {
  theme: 'dark' | 'light';
  smilesInput: string;
  targetInput: string;
  recentSearches: string[];
  report: ReportState;
  setSmilesInput: (smiles: string) => void;
  setTargetInput: (target: string) => void;
  addRecentSearch: (query: string) => void;
  toggleTheme: () => void;
  setReport: (report: Partial<ReportState>) => void;
  generateReport: (analysisData: any) => Promise<void>;
  clearReport: () => void;
}

export const useAppStore = create<AppState>()(
  persist(
    (set) => ({
      theme: 'dark',
      smilesInput: 'CC(=O)OC1=CC=CC=C1C(=O)O', // Default Aspirin
      targetInput: 'EGFR',
      recentSearches: ['Aspirin', 'Ibuprofen', 'CC(=O)OC1=CC=CC=C1C(=O)O'],
      report: {
        status: 'idle',
        data: null,
        error: null,
      },
      setSmilesInput: (smiles) => set({ smilesInput: smiles }),
      setTargetInput: (target) => set({ targetInput: target }),
      addRecentSearch: (query) =>
        set((state) => ({
          recentSearches: [query, ...state.recentSearches.filter((s) => s !== query)].slice(0, 8),
        })),
      toggleTheme: () =>
        set((state) => ({ theme: state.theme === 'dark' ? 'light' : 'dark' })),
      setReport: (partial) =>
        set((state) => ({ report: { ...state.report, ...partial } })),
      generateReport: async (analysisData: any) => {
        set({ report: { status: 'generating', data: null, error: null } });
        try {
          const reportData = await generateResearchReport(analysisData);
          set({ report: { status: 'completed', data: reportData, error: null } });
        } catch (err: any) {
          set({
            report: {
              status: 'error',
              data: null,
              error: err?.message || 'Unable to generate report. Please retry.',
            },
          });
        }
      },
      clearReport: () =>
        set({ report: { status: 'idle', data: null, error: null } }),
    }),
    {
      name: 'dtiv-app-state',
      partialize: (state) => ({
        theme: state.theme,
        smilesInput: state.smilesInput,
        targetInput: state.targetInput,
        recentSearches: state.recentSearches,
      }),
    }
  )
);


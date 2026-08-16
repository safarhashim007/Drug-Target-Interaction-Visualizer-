import { create } from 'zustand';
import { persist } from 'zustand/middleware';
import { ReportState, ResearchReportData } from '@/types/api';
import { generateResearchReport } from '@/services/reportService';

export type ReportType = 'basic' | 'scientific' | 'publication';

export interface UserStats {
  moleculesAnalyzed: number;
  screeningRuns: number;
  dockingPoses: number;
  reportsGenerated: number;
}

export interface ActivityItem {
  id: string;
  title: string;
  target: string;
  time: string;
  path: string;
}

export interface NotificationItem {
  id: string;
  type: 'screening' | 'alert' | 'report' | 'system' | 'docking';
  title: string;
  description: string;
  timestamp: string;
  read: boolean;
  actionPath?: string;
  actionLabel?: string;
}

interface AppState {
  theme: 'dark' | 'light';
  smilesInput: string;
  targetInput: string;
  recentSearches: string[];
  report: ReportState;
  selectedReportType: ReportType;
  // Authentication State
  isAuthenticated: boolean;
  setAuthenticated: (authenticated: boolean) => void;
  logout: () => void;

  // Real Dynamic User Stats & History
  stats: UserStats;
  activityHistory: ActivityItem[];
  notifications: NotificationItem[];

  // Setters & Actions
  setSmilesInput: (smiles: string) => void;
  setTargetInput: (target: string) => void;
  setSelectedReportType: (type: ReportType) => void;
  addRecentSearch: (query: string) => void;
  setTheme: (theme: 'dark' | 'light') => void;
  toggleTheme: () => void;
  setReport: (report: Partial<ReportState>) => void;
  generateReport: (analysisData: any, reportType?: ReportType) => Promise<void>;
  clearReport: () => void;

  // Dynamic Activity Triggers
  recordAnalysis: (compound: string, target: string) => void;
  recordScreening: (compound: string, targetCount?: number) => void;
  recordDocking: (compound: string, target: string, energy?: number | string) => void;
  recordReport: (compound: string, target: string) => void;

  // Notification Actions
  addNotification: (item: Omit<NotificationItem, 'id' | 'timestamp' | 'read'>) => void;
  markNotificationRead: (id: string) => void;
  markAllNotificationsRead: () => void;
  clearNotifications: () => void;
  resetAllUserData: () => void;
}

export const useAppStore = create<AppState>()(
  persist(
    (set, get) => ({
      theme: 'light',
      isAuthenticated: false,
      smilesInput: '',
      targetInput: '',
      recentSearches: [],
      selectedReportType: 'scientific',
      report: {
        status: 'idle',
        data: null,
        error: null,
      },

      setAuthenticated: (authenticated) => set({ isAuthenticated: authenticated }),

      logout: () => {
        set({ isAuthenticated: false });
      },

      // Initial clean state (zeros)
      stats: {
        moleculesAnalyzed: 0,
        screeningRuns: 0,
        dockingPoses: 0,
        reportsGenerated: 0,
      },
      activityHistory: [],
      notifications: [],

      setSmilesInput: (smiles) => set({ smilesInput: smiles }),
      setTargetInput: (target) => set({ targetInput: target }),
      setSelectedReportType: (type) => set({ selectedReportType: type }),
      addRecentSearch: (query) =>
        set((state) => ({
          recentSearches: [query, ...state.recentSearches.filter((s) => s !== query)].slice(0, 8),
        })),
      setTheme: (theme) => set({ theme }),
      toggleTheme: () =>
        set((state) => ({ theme: state.theme === 'dark' ? 'light' : 'dark' })),
      setReport: (partial) =>
        set((state) => ({ report: { ...state.report, ...partial } })),

      recordAnalysis: (compound, target) => {
        const title = `${compound || 'Compound'} Analysis`;
        const time = 'Just now';
        const newActivity: ActivityItem = {
          id: `act_${Date.now()}`,
          title,
          target: target || 'COX-2',
          time,
          path: '/',
        };
        const newNotification: NotificationItem = {
          id: `notif_${Date.now()}`,
          type: 'system',
          title: 'Analysis Pipeline Finished',
          description: `Molecular descriptor & affinity calculation completed for ${compound || 'compound'}.`,
          timestamp: 'Just now',
          read: false,
          actionPath: '/',
          actionLabel: 'View Analysis',
        };

        set((state) => ({
          stats: {
            ...state.stats,
            moleculesAnalyzed: state.stats.moleculesAnalyzed + 1,
          },
          activityHistory: [newActivity, ...state.activityHistory].slice(0, 10),
          notifications: [newNotification, ...state.notifications].slice(0, 20),
        }));
      },

      recordScreening: (compound, targetCount = 50) => {
        const title = `${compound || 'Compound'} Target Screen`;
        const newActivity: ActivityItem = {
          id: `act_${Date.now()}`,
          title,
          target: `${targetCount}-target panel`,
          time: 'Just now',
          path: '/virtual-screening',
        };
        const newNotification: NotificationItem = {
          id: `notif_${Date.now()}`,
          type: 'screening',
          title: 'Virtual Screening Completed',
          description: `Screened ${compound || 'candidate'} across target panel. Kinase & receptor affinities calculated.`,
          timestamp: 'Just now',
          read: false,
          actionPath: '/virtual-screening',
          actionLabel: 'View Results',
        };

        set((state) => ({
          stats: {
            ...state.stats,
            screeningRuns: state.stats.screeningRuns + 1,
          },
          activityHistory: [newActivity, ...state.activityHistory].slice(0, 10),
          notifications: [newNotification, ...state.notifications].slice(0, 20),
        }));
      },

      recordDocking: (compound, target, energy) => {
        const energyStr = energy ? ` (${energy} kcal/mol)` : '';
        const title = `Docking against ${target || 'Receptor'}`;
        const newActivity: ActivityItem = {
          id: `act_${Date.now()}`,
          title,
          target: target || 'PDB Active Site',
          time: 'Just now',
          path: '/docking',
        };
        const newNotification: NotificationItem = {
          id: `notif_${Date.now()}`,
          type: 'docking',
          title: 'Molecular Docking Converged',
          description: `AutoDock Vina pose search completed for ${compound || 'ligand'} against ${target || 'target'}${energyStr}.`,
          timestamp: 'Just now',
          read: false,
          actionPath: '/docking',
          actionLabel: 'View 3D Poses',
        };

        set((state) => ({
          stats: {
            ...state.stats,
            dockingPoses: state.stats.dockingPoses + 1,
          },
          activityHistory: [newActivity, ...state.activityHistory].slice(0, 10),
          notifications: [newNotification, ...state.notifications].slice(0, 20),
        }));
      },

      recordReport: (compound, target) => {
        const title = `${compound || 'Compound'} Research Dossier`;
        const newActivity: ActivityItem = {
          id: `act_${Date.now()}`,
          title,
          target: target || 'Target',
          time: 'Just now',
          path: '/reports',
        };
        const newNotification: NotificationItem = {
          id: `notif_${Date.now()}`,
          type: 'report',
          title: 'Research Report Generated',
          description: `Publication dossier synthesized for ${compound || 'candidate'} against ${target || 'target'}.`,
          timestamp: 'Just now',
          read: false,
          actionPath: '/reports',
          actionLabel: 'Download Report',
        };

        set((state) => ({
          stats: {
            ...state.stats,
            reportsGenerated: state.stats.reportsGenerated + 1,
          },
          activityHistory: [newActivity, ...state.activityHistory].slice(0, 10),
          notifications: [newNotification, ...state.notifications].slice(0, 20),
        }));
      },

      addNotification: (item) => {
        const newNotif: NotificationItem = {
          ...item,
          id: `notif_${Date.now()}`,
          timestamp: 'Just now',
          read: false,
        };
        set((state) => ({
          notifications: [newNotif, ...state.notifications].slice(0, 20),
        }));
      },

      markNotificationRead: (id) =>
        set((state) => ({
          notifications: state.notifications.map((n) =>
            n.id === id ? { ...n, read: !n.read } : n
          ),
        })),

      markAllNotificationsRead: () =>
        set((state) => ({
          notifications: state.notifications.map((n) => ({ ...n, read: true })),
        })),

      clearNotifications: () => set({ notifications: [] }),

      resetAllUserData: () =>
        set({
          stats: {
            moleculesAnalyzed: 0,
            screeningRuns: 0,
            dockingPoses: 0,
            reportsGenerated: 0,
          },
          activityHistory: [],
          notifications: [],
          recentSearches: [],
        }),

      generateReport: async (analysisData: any, reportType?: ReportType) => {
        if (reportType) {
          set({ selectedReportType: reportType });
        }
        set({ report: { status: 'generating', data: null, error: null } });
        try {
          const reportData = await generateResearchReport(analysisData);
          set({ report: { status: 'completed', data: reportData, error: null } });
          get().recordReport(analysisData?.name || analysisData?.compound || 'Compound', analysisData?.target || 'Target');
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
      name: 'dtiv-app-state-v3',
      partialize: (state) => ({
        theme: state.theme,
        isAuthenticated: state.isAuthenticated,
        recentSearches: state.recentSearches,
        selectedReportType: state.selectedReportType,
        stats: state.stats,
        activityHistory: state.activityHistory,
        notifications: state.notifications,
      }),
    }
  )
);

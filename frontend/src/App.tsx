import React from 'react';
import { BrowserRouter, Routes, Route, Navigate, useLocation } from 'react-router-dom';
import { QueryClient, QueryClientProvider } from '@tanstack/react-query';
import { useAppStore } from '@/store/useAppStore';
import { MainLayout } from '@/components/layouts/MainLayout';

import { LoginPage } from '@/pages/LoginPage';
import { DashboardPage } from '@/pages/DashboardPage';
import { CopilotPage } from '@/pages/CopilotPage';
import { CompoundSearchPage } from '@/pages/CompoundSearchPage';
import { MolecularIntelligencePage } from '@/pages/MolecularIntelligencePage';
import { ADMETPage } from '@/pages/ADMETPage';
import { BindingAffinityPage } from '@/pages/BindingAffinityPage';
import { VirtualScreeningPage } from '@/pages/VirtualScreeningPage';
import { DockingPage } from '@/pages/DockingPage';
import { KnowledgeGraphPage } from '@/pages/KnowledgeGraphPage';
import { DrugRepurposingPage } from '@/pages/DrugRepurposingPage';
import { LeadOptimizationPage } from '@/pages/LeadOptimizationPage';
import { SimulationPage } from '@/pages/SimulationPage';
import { ReportsPage } from '@/pages/ReportsPage';
import { SettingsPage } from '@/pages/SettingsPage';
import { NotificationsPage } from '@/pages/NotificationsPage';
import { ProfilePage } from '@/pages/ProfilePage';

import { SplashScreen } from '@/components/ui/SplashScreen';

const queryClient = new QueryClient({
  defaultOptions: {
    queries: {
      refetchOnWindowFocus: false,
      retry: 1,
    },
  },
});

const ProtectedRoute: React.FC<{ children: React.ReactNode }> = ({ children }) => {
  const { isAuthenticated } = useAppStore();
  const location = useLocation();

  if (!isAuthenticated) {
    return <Navigate to="/login" state={{ from: location }} replace />;
  }

  return <>{children}</>;
};

export const App: React.FC = () => {
  const [showSplash, setShowSplash] = React.useState(true);

  return (
    <QueryClientProvider client={queryClient}>
      {showSplash && (
        <SplashScreen
          durationMs={2100}
          onComplete={() => setShowSplash(false)}
        />
      )}
      <BrowserRouter>
        <Routes>
          <Route path="/login" element={<LoginPage />} />
          <Route
            path="/"
            element={
              <ProtectedRoute>
                <MainLayout />
              </ProtectedRoute>
            }
          >
            <Route index element={<DashboardPage />} />
            <Route path="copilot" element={<CopilotPage />} />
            <Route path="compound-search" element={<CompoundSearchPage />} />
            <Route path="molecular-intelligence" element={<MolecularIntelligencePage />} />
            <Route path="admet" element={<ADMETPage />} />
            <Route path="binding-affinity" element={<BindingAffinityPage />} />
            <Route path="virtual-screening" element={<VirtualScreeningPage />} />
            <Route path="docking" element={<DockingPage />} />
            <Route path="knowledge-graph" element={<KnowledgeGraphPage />} />
            <Route path="drug-repurposing" element={<DrugRepurposingPage />} />
            <Route path="lead-optimization" element={<LeadOptimizationPage />} />
            <Route path="simulation" element={<SimulationPage />} />
            <Route path="reports" element={<ReportsPage />} />
            <Route path="settings" element={<SettingsPage />} />
            <Route path="notifications" element={<NotificationsPage />} />
            <Route path="profile" element={<ProfilePage />} />
            <Route path="*" element={<Navigate to="/" replace />} />
          </Route>
        </Routes>
      </BrowserRouter>
    </QueryClientProvider>
  );
};

export default App;

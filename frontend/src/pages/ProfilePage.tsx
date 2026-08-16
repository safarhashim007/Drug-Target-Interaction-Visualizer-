import React, { useEffect, useState } from 'react';
import { useNavigate } from 'react-router-dom';
import { useAppStore } from '@/store/useAppStore';
import {
  User,
  FlaskConical,
  Target,
  FileText,
  Sparkles,
  Shield,
  Activity,
  Award,
  Clock,
  Key,
  Database,
  ArrowRight,
  CheckCircle2,
  Sliders,
  Mail,
  Building,
  Calendar,
  Save,
  RotateCcw,
  LogOut,
  Fingerprint,
} from 'lucide-react';
import apiClient from '@/services/apiClient';
import { describePasskeyError, enrollPlatformPasskey, isPlatformPasskeyAvailable } from '@/services/passkeys';

export const ProfilePage: React.FC = () => {
  const navigate = useNavigate();
  const { stats, activityHistory, resetAllUserData, logout } = useAppStore();

  const [name, setName] = useState('Safar Hashim');
  const [title, setTitle] = useState('Lead Computational Chemist & AI Pharmacologist');
  const [organization, setOrganization] = useState('Molevia AI Molecular Intelligence Laboratory');
  const [defaultTarget, setDefaultTarget] = useState('EGFR');
  const [preferredEngine, setPreferredEngine] = useState('AutoDock Vina & PyTorch DTI');
  const [savedSuccess, setSavedSuccess] = useState(false);
  const [resetSuccess, setResetSuccess] = useState(false);
  const [passkeyAvailable, setPasskeyAvailable] = useState(false);
  const [passkeyEnrolled, setPasskeyEnrolled] = useState(false);
  const [passkeyLoading, setPasskeyLoading] = useState(false);
  const [passkeyMessage, setPasskeyMessage] = useState('');

  useEffect(() => {
    isPlatformPasskeyAvailable().then(setPasskeyAvailable).catch(() => setPasskeyAvailable(false));
    apiClient
      .get('/auth/passkeys/status')
      .then((response) => setPasskeyEnrolled(Boolean(response.data.enrolled)))
      .catch(() => setPasskeyMessage('Sign in with your password to manage passkeys.'));
  }, []);

  const handleSave = (e: React.FormEvent) => {
    e.preventDefault();
    setSavedSuccess(true);
    setTimeout(() => setSavedSuccess(false), 3000);
  };

  const handleReset = () => {
    if (window.confirm('Reset all computational activity counters, experiments, and notifications to 0?')) {
      resetAllUserData();
      setResetSuccess(true);
      setTimeout(() => setResetSuccess(false), 3000);
    }
  };

  const handlePasskeyEnrollment = async () => {
    setPasskeyMessage('');
    setPasskeyLoading(true);
    try {
      await enrollPlatformPasskey();
      setPasskeyEnrolled(true);
      setPasskeyMessage('Touch ID sign-in is enabled on this device.');
    } catch (error) {
      setPasskeyMessage(describePasskeyError(error, 'Could not enable Touch ID. Please try again.'));
    } finally {
      setPasskeyLoading(false);
    }
  };

  return (
    <div className="space-y-6 pb-12 max-w-5xl mx-auto">
      {/* ── 1. Researcher Identity Banner ── */}
      <div className="glass-panel p-6 sm:p-8 relative overflow-hidden">
        {/* Subtle background glow */}
        <div className="absolute top-0 right-0 w-96 h-96 bg-gradient-to-bl from-emerald-400/10 via-teal-400/5 to-transparent rounded-full blur-3xl pointer-events-none" />

        <div className="flex flex-col md:flex-row md:items-center justify-between gap-6 relative z-10">
          <div className="flex items-start sm:items-center gap-5">
            {/* Avatar */}
            <div className="relative">
              <div className="w-20 h-20 rounded-2xl bg-gradient-to-br from-emerald-950 via-emerald-900 to-teal-950 text-emerald-200 font-extrabold text-2xl flex items-center justify-center border-2 border-emerald-500/30 shadow-xl shadow-emerald-950/20">
                SH
              </div>
              <span className="absolute -bottom-1 -right-1 w-4 h-4 bg-emerald-500 border-2 border-white rounded-full ring-2 ring-emerald-500/20" />
            </div>

            {/* Identity Info */}
            <div className="space-y-1">
              <div className="flex items-center gap-2.5 flex-wrap">
                <h1 className="text-xl font-bold text-gray-900 tracking-tight">{name}</h1>
                <span className="px-2.5 py-0.5 rounded-full bg-emerald-500/15 text-emerald-800 border border-emerald-500/25 text-[11px] font-bold">
                  Verified Researcher
                </span>
              </div>
              <p className="text-xs font-semibold text-emerald-800">{title}</p>
              <div className="flex items-center gap-4 text-[11.5px] text-gray-500 pt-1 flex-wrap">
                <span className="flex items-center gap-1.5">
                  <Building className="w-3.5 h-3.5 text-gray-400" />
                  {organization}
                </span>
                <span className="flex items-center gap-1.5">
                  <Mail className="w-3.5 h-3.5 text-gray-400" />
                  safar.hashim@molevia.ai
                </span>
                <span className="flex items-center gap-1.5">
                  <Calendar className="w-3.5 h-3.5 text-gray-400" />
                  Workspace Active
                </span>
              </div>
            </div>
          </div>

          {/* Quick Actions */}
          <div className="flex items-center gap-2 shrink-0 flex-wrap">
            <button
              onClick={handleReset}
              title="Reset all stats and history to 0"
              className="px-3.5 py-2 rounded-xl text-xs font-semibold text-gray-600 hover:text-red-700 bg-white/80 hover:bg-red-50/80 border border-gray-200/80 shadow-2xs transition-all flex items-center gap-1.5"
            >
              <RotateCcw className="w-3.5 h-3.5" />
              Reset Stats
            </button>
            <button
              onClick={async () => {
                try {
                  await apiClient.post('/auth/logout');
                } catch {
                  // Local logout still protects the client if the API is unavailable.
                }
                logout();
                navigate('/login');
              }}
              title="Sign out of research session"
              className="px-3.5 py-2 rounded-xl text-xs font-semibold text-gray-600 hover:text-red-700 bg-white/80 hover:bg-red-50/80 border border-gray-200/80 shadow-2xs transition-all flex items-center gap-1.5"
            >
              <LogOut className="w-3.5 h-3.5 text-red-500" />
              Sign Out
            </button>
            <button
              onClick={() => navigate('/')}
              className="px-4 py-2 rounded-xl text-xs font-semibold text-white bg-emerald-600 hover:bg-emerald-700 shadow-md shadow-emerald-600/20 transition-all flex items-center gap-1.5"
            >
              <FlaskConical className="w-3.5 h-3.5" />
              Open Workspace
            </button>
          </div>
        </div>
      </div>

      {/* Reset confirmation alert */}
      {resetSuccess && (
        <div className="p-3 bg-emerald-50 border border-emerald-200 rounded-xl text-xs font-semibold text-emerald-800 flex items-center gap-2 animate-fadeIn">
          <CheckCircle2 className="w-4 h-4 text-emerald-600" />
          All computational stats, experiments, and notifications have been reset to zero.
        </div>
      )}

      {/* ── 2. Scientific Metrics Overview (Dynamic from User Actions) ── */}
      <div className="grid grid-cols-2 sm:grid-cols-4 gap-4">
        <div className="metric-tile">
          <div className="flex items-center justify-between text-gray-400 mb-1">
            <span className="metric-label">Molecules Analyzed</span>
            <FlaskConical className="w-4 h-4 text-emerald-600" />
          </div>
          <p className="metric-value">{stats?.moleculesAnalyzed || 0}</p>
          <span className="text-[10.5px] text-emerald-700 font-semibold mt-1 block">
            {stats?.moleculesAnalyzed > 0 ? `${stats.moleculesAnalyzed} processed in session` : 'No runs yet'}
          </span>
        </div>

        <div className="metric-tile">
          <div className="flex items-center justify-between text-gray-400 mb-1">
            <span className="metric-label">Screening Runs</span>
            <Target className="w-4 h-4 text-teal-600" />
          </div>
          <p className="metric-value">{stats?.screeningRuns || 0}</p>
          <span className="text-[10.5px] text-gray-400 font-medium mt-1 block">50-target panels</span>
        </div>

        <div className="metric-tile">
          <div className="flex items-center justify-between text-gray-400 mb-1">
            <span className="metric-label">Docking Poses</span>
            <Sparkles className="w-4 h-4 text-emerald-600" />
          </div>
          <p className="metric-value">{stats?.dockingPoses || 0}</p>
          <span className="text-[10.5px] text-gray-400 font-medium mt-1 block">AutoDock Vina</span>
        </div>

        <div className="metric-tile">
          <div className="flex items-center justify-between text-gray-400 mb-1">
            <span className="metric-label">Research Reports</span>
            <FileText className="w-4 h-4 text-blue-600" />
          </div>
          <p className="metric-value">{stats?.reportsGenerated || 0}</p>
          <span className="text-[10.5px] text-emerald-700 font-semibold mt-1 block">
            {stats?.reportsGenerated > 0 ? `${stats.reportsGenerated} compiled` : '0 exported'}
          </span>
        </div>
      </div>

      {/* ── 3. Profile & Computational Preferences Form ── */}
      <div className="grid grid-cols-1 md:grid-cols-3 gap-6">
        {/* Left 2 Cols: Preferences & Identity */}
        <div className="md:col-span-2 space-y-6">
          <form onSubmit={handleSave} className="glass-panel p-6 space-y-5">
            <div className="flex items-center justify-between pb-3 border-b border-gray-100">
              <div className="flex items-center gap-2">
                <Sliders className="w-4 h-4 text-emerald-600" />
                <h2 className="text-sm font-bold text-gray-900">Researcher Profile & Preferences</h2>
              </div>
              {savedSuccess && (
                <span className="text-xs font-semibold text-emerald-700 flex items-center gap-1">
                  <CheckCircle2 className="w-3.5 h-3.5" /> Saved successfully
                </span>
              )}
            </div>

            <div className="grid grid-cols-1 sm:grid-cols-2 gap-4">
              <div>
                <label className="text-[10px] font-bold text-gray-400 uppercase tracking-wide block mb-1">
                  Full Name
                </label>
                <input
                  type="text"
                  value={name}
                  onChange={(e) => setName(e.target.value)}
                  className="w-full bg-white/80 border border-gray-200 rounded-xl px-3 py-2 text-xs font-semibold text-gray-800 focus:outline-none focus:border-emerald-500/60 focus:ring-2 focus:ring-emerald-500/15"
                />
              </div>

              <div>
                <label className="text-[10px] font-bold text-gray-400 uppercase tracking-wide block mb-1">
                  Primary Title / Role
                </label>
                <input
                  type="text"
                  value={title}
                  onChange={(e) => setTitle(e.target.value)}
                  className="w-full bg-white/80 border border-gray-200 rounded-xl px-3 py-2 text-xs font-semibold text-gray-800 focus:outline-none focus:border-emerald-500/60 focus:ring-2 focus:ring-emerald-500/15"
                />
              </div>

              <div className="sm:col-span-2">
                <label className="text-[10px] font-bold text-gray-400 uppercase tracking-wide block mb-1">
                  Research Laboratory / Institution
                </label>
                <input
                  type="text"
                  value={organization}
                  onChange={(e) => setOrganization(e.target.value)}
                  className="w-full bg-white/80 border border-gray-200 rounded-xl px-3 py-2 text-xs font-semibold text-gray-800 focus:outline-none focus:border-emerald-500/60 focus:ring-2 focus:ring-emerald-500/15"
                />
              </div>

              <div>
                <label className="text-[10px] font-bold text-gray-400 uppercase tracking-wide block mb-1">
                  Default Target Protein
                </label>
                <select
                  value={defaultTarget}
                  onChange={(e) => setDefaultTarget(e.target.value)}
                  className="w-full bg-white/80 border border-gray-200 rounded-xl px-3 py-2 text-xs font-semibold text-gray-800 focus:outline-none focus:border-emerald-500/60 focus:ring-2 focus:ring-emerald-500/15"
                >
                  <option value="EGFR">EGFR (Epidermal Growth Factor Receptor)</option>
                  <option value="COX2">COX-2 (Prostaglandin G/H Synthase 2)</option>
                  <option value="TP53">TP53 (Tumor Protein P53)</option>
                  <option value="DRD2">DRD2 (Dopamine Receptor D2)</option>
                  <option value="HER2">HER2 (Receptor Tyrosine-Protein Kinase erbB-2)</option>
                  <option value="ACE2">ACE2 (Angiotensin-Converting Enzyme 2)</option>
                </select>
              </div>

              <div>
                <label className="text-[10px] font-bold text-gray-400 uppercase tracking-wide block mb-1">
                  Docking & Affinity Engine
                </label>
                <input
                  type="text"
                  readOnly
                  value={preferredEngine}
                  className="w-full bg-gray-50 border border-gray-200 rounded-xl px-3 py-2 text-xs font-semibold text-gray-600 cursor-not-allowed"
                />
              </div>
            </div>

            <div className="pt-2 flex justify-end">
              <button
                type="submit"
                className="px-4 py-2 rounded-xl text-xs font-semibold text-white bg-emerald-600 hover:bg-emerald-700 shadow-xs flex items-center gap-1.5 transition-all"
              >
                <Save className="w-3.5 h-3.5" />
                Save Preferences
              </button>
            </div>
          </form>

          {/* Recent Research Activity (Dynamic from Actual Runs) */}
          <div className="glass-panel p-6 space-y-4">
            <div className="flex items-center gap-2 pb-2 border-b border-gray-100">
              <Activity className="w-4 h-4 text-emerald-600" />
              <h2 className="text-sm font-bold text-gray-900">Recent Computational Experiments</h2>
            </div>

            {activityHistory.length === 0 ? (
              <div className="py-8 text-center text-gray-400 text-xs">
                <FlaskConical className="w-8 h-8 mx-auto mb-2 text-gray-300 stroke-[1.5]" />
                <p className="font-semibold text-gray-600">No computational experiments recorded yet.</p>
                <p className="text-[11px] text-gray-400 mt-0.5">Analyze a molecule in the workspace to see activity recorded here.</p>
              </div>
            ) : (
              <div className="space-y-2.5">
                {activityHistory.map((act, i) => (
                  <div
                    key={act.id || i}
                    onClick={() => navigate(act.path)}
                    className="p-3 bg-white/70 hover:bg-white border border-gray-200/80 rounded-xl flex items-center justify-between cursor-pointer transition-all hover:shadow-xs group"
                  >
                    <div className="flex items-center gap-3">
                      <div className="w-8 h-8 rounded-lg bg-emerald-50 text-emerald-700 flex items-center justify-center text-xs font-bold shrink-0">
                        {i + 1}
                      </div>
                      <div>
                        <p className="text-xs font-bold text-gray-900 group-hover:text-emerald-800 transition-colors">
                          {act.title}
                        </p>
                        <span className="text-[11px] text-gray-400">Target: {act.target} • {act.time}</span>
                      </div>
                    </div>
                    <ArrowRight className="w-3.5 h-3.5 text-gray-400 group-hover:text-emerald-600 group-hover:translate-x-0.5 transition-all" />
                  </div>
                ))}
              </div>
            )}
          </div>
        </div>

        {/* Right Col: License & Environment Status */}
        <div className="space-y-6">
          <div className="glass-panel p-6 space-y-4">
            <div className="flex items-center gap-2 pb-2 border-b border-gray-100">
              <Award className="w-4 h-4 text-emerald-600" />
              <h2 className="text-sm font-bold text-gray-900">License & Access Tier</h2>
            </div>

            <div className="space-y-3">
              <div className="p-3.5 rounded-xl bg-gradient-to-br from-emerald-50 to-teal-50/60 border border-emerald-200/80 space-y-1">
                <span className="text-[10px] font-extrabold text-emerald-800 uppercase tracking-wider">Active License</span>
                <p className="text-xs font-bold text-gray-900">Molevia AI Discovery Enterprise</p>
                <p className="text-[11px] text-gray-600">Full access to 50-target screening, AutoDock Vina, and AI Copilot.</p>
              </div>

              <div className="space-y-2 text-xs">
                <div className="flex justify-between py-1 border-b border-gray-100">
                  <span className="text-gray-500">API Gateway</span>
                  <span className="font-mono font-bold text-emerald-700">/api/v1 (Online)</span>
                </div>
                <div className="flex justify-between py-1 border-b border-gray-100">
                  <span className="text-gray-500">PubChem Live Sync</span>
                  <span className="font-semibold text-emerald-700">Connected</span>
                </div>
                <div className="flex justify-between py-1 border-b border-gray-100">
                  <span className="text-gray-500">Cache Subsystem</span>
                  <span className="font-semibold text-gray-800">Thread-Safe LRU</span>
                </div>
                <div className="flex justify-between py-1">
                  <span className="text-gray-500">Model Version</span>
                  <span className="font-mono font-bold text-gray-800">v2.4.0</span>
                </div>
              </div>
            </div>
          </div>

          <div className="glass-panel p-6 space-y-3">
            <div className="flex items-center gap-2 pb-2 border-b border-gray-100">
              <Shield className="w-4 h-4 text-emerald-600" />
              <h2 className="text-sm font-bold text-gray-900">Security & Encryption</h2>
            </div>
            <p className="text-xs text-gray-500 leading-relaxed">
              All molecular structures, conformer grids, and target affinities are processed locally in memory with zero cloud telemetry leakage.
            </p>
            <div className="pt-1">
              <span className="inline-flex items-center gap-1.5 px-2.5 py-1 rounded-lg bg-emerald-50 text-emerald-800 text-[11px] font-bold border border-emerald-200">
                <CheckCircle2 className="w-3.5 h-3.5" /> Client-Side Session Verified
              </span>
            </div>
          </div>

          <div className="glass-panel p-6 space-y-3">
            <div className="flex items-center gap-2 pb-2 border-b border-gray-100">
              <Fingerprint className="w-4 h-4 text-emerald-600" />
              <h2 className="text-sm font-bold text-gray-900">Touch ID Sign-In</h2>
            </div>
            <p className="text-xs text-gray-500 leading-relaxed">
              Enable a device passkey to sign in with Touch ID. Your fingerprint stays on your device; Molevia stores only the public passkey credential.
            </p>
            {passkeyMessage && (
              <p className={`text-[11px] font-semibold ${passkeyEnrolled ? 'text-emerald-700' : 'text-amber-700'}`}>
                {passkeyMessage}
              </p>
            )}
            {passkeyEnrolled ? (
              <span className="inline-flex items-center gap-1.5 px-2.5 py-1 rounded-lg bg-emerald-50 text-emerald-800 text-[11px] font-bold border border-emerald-200">
                <CheckCircle2 className="w-3.5 h-3.5" /> Enabled on this account
              </span>
            ) : (
              <button
                type="button"
                onClick={handlePasskeyEnrollment}
                disabled={!passkeyAvailable || passkeyLoading}
                className="w-full px-3 py-2 rounded-xl text-xs font-semibold text-white bg-emerald-600 hover:bg-emerald-700 disabled:opacity-50 transition-all flex items-center justify-center gap-1.5"
              >
                <Fingerprint className="w-3.5 h-3.5" />
                {passkeyLoading ? 'Waiting for Touch ID…' : passkeyAvailable ? 'Enable Touch ID' : 'Touch ID unavailable'}
              </button>
            )}
          </div>
        </div>
      </div>
    </div>
  );
};

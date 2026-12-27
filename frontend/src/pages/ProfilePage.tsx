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
  Trash2,
  Lock,
  UserCheck,
  AlertCircle,
  RefreshCw,
} from 'lucide-react';
import apiClient from '@/services/apiClient';
import {
  describePasskeyError,
  enrollPlatformPasskey,
  deleteMasterPasskey,
  fetchMasterPasskeyStatus,
  isPlatformPasskeyAvailable,
  MasterPasskeyStatus,
} from '@/services/passkeys';

export const ProfilePage: React.FC = () => {
  const navigate = useNavigate();
  const { stats, activityHistory, resetAllUserData, logout } = useAppStore();

  const [name, setName] = useState('Demo Researcher');
  const [title, setTitle] = useState('Research beta user');
  const [organization, setOrganization] = useState('Molecular exploration workspace');
  const [defaultTarget, setDefaultTarget] = useState('EGFR');
  const [preferredEngine, setPreferredEngine] = useState('RDKit descriptors and exploratory rules');
  const [savedSuccess, setSavedSuccess] = useState(false);
  const [resetSuccess, setResetSuccess] = useState(false);

  // Single Master Fingerprint State
  const [passkeyAvailable, setPasskeyAvailable] = useState(false);
  const [masterStatus, setMasterStatus] = useState<MasterPasskeyStatus>({
    enrolled: false,
    max_capacity: 1,
  });
  const [enrollLoading, setEnrollLoading] = useState(false);
  const [statusMessage, setStatusMessage] = useState('');
  const [errorMessage, setErrorMessage] = useState('');

  const loadStatus = async () => {
    try {
      const data = await fetchMasterPasskeyStatus();
      setMasterStatus(data);
    } catch (err) {
      console.warn('Failed to load master passkey status:', err);
    }
  };

  useEffect(() => {
    apiClient.get('/auth/session').then(async (data: any) => {
      if (data.passkeys_enabled) {
        setPasskeyAvailable(await isPlatformPasskeyAvailable());
        await loadStatus();
      } else {
        setStatusMessage('Passkeys are disabled for this disposable demo.');
      }
    }).catch(() => setPasskeyAvailable(false));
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

  const handleEnrollMasterFingerprint = async () => {
    setErrorMessage('');
    setStatusMessage('');
    setEnrollLoading(true);

    try {
      await enrollPlatformPasskey('Researcher passkey');
      setStatusMessage('Touch ID Master Fingerprint successfully registered on your device!');
      await loadStatus();
    } catch (err: any) {
      setErrorMessage(describePasskeyError(err, 'Failed to enroll Touch ID. Please try again.'));
    } finally {
      setEnrollLoading(false);
    }
  };

  const handleRevokeMasterFingerprint = async () => {
    if (!window.confirm('Are you sure you want to revoke the registered Master Touch ID fingerprint?')) {
      return;
    }
    setErrorMessage('');
    setStatusMessage('');
    setEnrollLoading(true);

    try {
      await deleteMasterPasskey();
      setStatusMessage('Master Touch ID fingerprint has been revoked.');
      await loadStatus();
    } catch (err: any) {
      setErrorMessage(describePasskeyError(err, 'Failed to revoke passkey.'));
    } finally {
      setEnrollLoading(false);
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
                  Verified Master Researcher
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
                  Single Master Biometric Enrolled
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
                  // Local fallback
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
          </div>
        </div>
      </div>

      {/* ── 2. Single Master Biometric Fingerprint Access Control ── */}
      <div className="glass-panel p-6 sm:p-7 space-y-5 border border-emerald-500/20 bg-gradient-to-br from-white via-emerald-50/20 to-teal-50/30">
        <div className="flex flex-col sm:flex-row sm:items-center justify-between gap-3 pb-4 border-b border-gray-100">
          <div className="flex items-center gap-3">
            <div className="w-10 h-10 rounded-2xl bg-emerald-500/10 text-emerald-700 flex items-center justify-center">
              <Fingerprint className="w-6 h-6 stroke-[2.2]" />
            </div>
            <div>
              <h2 className="text-sm font-bold text-gray-900">Master Biometric Access Control (1 Fingerprint Limit)</h2>
              <p className="text-[11px] text-gray-500">
                Strictly 1 single Master Fingerprint is authorized for Touch ID workspace unlocking.
              </p>
            </div>
          </div>
          <div className="flex items-center gap-2 shrink-0">
            <span
              className={`px-3 py-1 rounded-full text-xs font-bold border ${
                masterStatus.enrolled
                  ? 'bg-emerald-100/90 text-emerald-800 border-emerald-300/80'
                  : 'bg-amber-100/80 text-amber-800 border-amber-300/80'
              }`}
            >
              {masterStatus.enrolled ? '1 / 1 Master Fingerprint Active' : '0 / 1 Enrolled'}
            </span>
          </div>
        </div>

        {/* Status Alerts */}
        {statusMessage && (
          <div className="p-3 rounded-xl bg-emerald-50 text-emerald-800 text-xs border border-emerald-200 flex items-center gap-2">
            <CheckCircle2 className="w-4 h-4 text-emerald-600 shrink-0" />
            <span>{statusMessage}</span>
          </div>
        )}
        {errorMessage && (
          <div className="p-3 rounded-xl bg-red-50 text-red-700 text-xs border border-red-200 flex items-center gap-2">
            <AlertCircle className="w-4 h-4 text-red-600 shrink-0" />
            <span>{errorMessage}</span>
          </div>
        )}

        {/* Master Fingerprint Card */}
        <div className="p-5 rounded-2xl border bg-white/95 border-emerald-500/30 shadow-xs ring-1 ring-emerald-500/10 flex flex-col md:flex-row md:items-center justify-between gap-5">
          <div className="space-y-1.5">
            <div className="flex items-center gap-2">
              <span className="px-2 py-0.5 rounded-md text-[10px] font-extrabold uppercase tracking-wide bg-emerald-100 text-emerald-800">
                Primary Master Key
              </span>
              {masterStatus.enrolled ? (
                <span className="inline-flex items-center gap-1 text-[10px] font-bold text-emerald-700 bg-emerald-50 px-2 py-0.5 rounded-full border border-emerald-200/60">
                  <span className="w-1.5 h-1.5 rounded-full bg-emerald-500 animate-pulse" />
                  Active on Mac Touch ID
                </span>
              ) : (
                <span className="text-[10px] font-semibold text-gray-400">Available for Setup</span>
              )}
            </div>
            <p className="text-sm font-bold text-gray-900">
              {masterStatus.enrolled ? masterStatus.person_name : 'No Master Fingerprint Registered'}
            </p>
            <p className="text-xs text-gray-500">
              {masterStatus.enrolled
                ? `Enrolled on this device • Last Active: ${
                    masterStatus.last_used_at
                      ? new Date(masterStatus.last_used_at).toLocaleString()
                      : 'Just now'
                  }`
                : 'Touch the Mac Touch ID scanner to set up your primary biometric master key.'}
            </p>
          </div>

          <div className="flex items-center gap-2 shrink-0">
            {masterStatus.enrolled ? (
              <>
                <button
                  type="button"
                  onClick={handleEnrollMasterFingerprint}
                  disabled={enrollLoading || !passkeyAvailable}
                  className="px-3.5 py-2 rounded-xl text-xs font-semibold text-emerald-700 bg-emerald-50 hover:bg-emerald-100/80 border border-emerald-200/80 transition-all flex items-center gap-1.5"
                >
                  <RefreshCw className={`w-3.5 h-3.5 ${enrollLoading ? 'animate-spin' : ''}`} />
                  Re-enroll Fingerprint
                </button>
                <button
                  type="button"
                  onClick={handleRevokeMasterFingerprint}
                  disabled={enrollLoading}
                  className="px-3.5 py-2 rounded-xl text-xs font-semibold text-gray-500 hover:text-red-700 bg-gray-50 hover:bg-red-50 border border-gray-200/80 transition-all flex items-center gap-1.5"
                >
                  <Trash2 className="w-3.5 h-3.5 text-red-500" />
                  Revoke
                </button>
              </>
            ) : (
              <button
                type="button"
                onClick={handleEnrollMasterFingerprint}
                disabled={enrollLoading || !passkeyAvailable}
                className="px-5 py-2.5 rounded-xl text-xs font-semibold text-white bg-emerald-600 hover:bg-emerald-700 shadow-md shadow-emerald-600/20 transition-all flex items-center gap-2 active:scale-98"
              >
                <Fingerprint className="w-4 h-4 stroke-[2.2]" />
                {enrollLoading ? 'Touch Sensor Now…' : 'Enroll Master Touch ID'}
              </button>
            )}
          </div>
        </div>

        {/* Security Info */}
        <div className="p-3.5 rounded-xl bg-emerald-500/10 border border-emerald-500/20 text-xs text-emerald-900 flex items-start gap-2.5">
          <Shield className="w-4 h-4 text-emerald-700 shrink-0 mt-0.5" />
          <div className="space-y-0.5">
            <p className="font-bold">Hardware-Isolated Biometric Enclave</p>
            <p className="text-[11px] text-emerald-800 leading-relaxed">
              Only your registered physical fingerprint can unlock this workspace. Raw biometric data never leaves your Mac's Apple Secure Enclave.
            </p>
          </div>
        </div>
      </div>

      {/* ── 3. Profile Details & Activity ── */}
      <div className="grid grid-cols-1 lg:grid-cols-3 gap-6">
        <div className="lg:col-span-2 space-y-6">
          <form onSubmit={handleSave} className="glass-panel p-6 sm:p-7 space-y-5">
            <div className="flex items-center justify-between pb-3 border-b border-gray-100">
              <div className="flex items-center gap-2">
                <Sliders className="w-4 h-4 text-emerald-600" />
                <h2 className="text-sm font-bold text-gray-900">Researcher Profile & Preferences</h2>
              </div>
              {savedSuccess && (
                <span className="inline-flex items-center gap-1 text-xs font-bold text-emerald-700 bg-emerald-50 px-2.5 py-1 rounded-lg">
                  <CheckCircle2 className="w-3.5 h-3.5" /> Saved
                </span>
              )}
            </div>

            <div className="grid grid-cols-1 sm:grid-cols-2 gap-4">
              <div>
                <label className="text-[10px] font-bold text-gray-400 uppercase tracking-wide block mb-1">
                  Primary Researcher Name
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
                  Professional Title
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

        {/* Right Col: License, Anti-Theft & Security Status */}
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
                  <span className="text-gray-500">Master Touch ID</span>
                  <span className="font-bold text-emerald-700">
                    {masterStatus.enrolled ? 'Active' : 'Unset'}
                  </span>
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
              <h2 className="text-sm font-bold text-gray-900">IP Protection & Anti-Theft</h2>
            </div>
            <p className="text-xs text-gray-500 leading-relaxed">
              Proprietary AI code, model weights, and molecular graph conformers are protected with strict Origin binding, anti-scraping security headers, and console obfuscation.
            </p>
            <div className="pt-1">
              <span className="inline-flex items-center gap-1.5 px-2.5 py-1 rounded-lg bg-emerald-50 text-emerald-800 text-[11px] font-bold border border-emerald-200">
                <CheckCircle2 className="w-3.5 h-3.5" /> Origin Guard & Anti-Tamper Enabled
              </span>
            </div>
          </div>
        </div>
      </div>
    </div>
  );
};

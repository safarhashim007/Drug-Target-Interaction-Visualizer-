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
  Plus,
  Trash2,
  Lock,
  UserCheck,
  AlertCircle,
  X,
} from 'lucide-react';
import apiClient from '@/services/apiClient';
import {
  describePasskeyError,
  enrollPlatformPasskey,
  authorizePasskeyEnrollment,
  fetchPasskeySlots,
  deletePasskeySlot,
  isPlatformPasskeyAvailable,
  PasskeySlot,
} from '@/services/passkeys';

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

  // Biometric 3-Person Passkey State
  const [passkeyAvailable, setPasskeyAvailable] = useState(false);
  const [slots, setSlots] = useState<PasskeySlot[]>([
    { slot: 1, occupied: false, person_name: 'Slot #1 Available' },
    { slot: 2, occupied: false, person_name: 'Slot #2 Available' },
    { slot: 3, occupied: false, person_name: 'Slot #3 Available' },
  ]);
  const [totalEnrolled, setTotalEnrolled] = useState(0);
  const [stepUpRequired, setStepUpRequired] = useState(false);

  // Enrollment Modal & Step-Up State
  const [isEnrollModalOpen, setIsEnrollModalOpen] = useState(false);
  const [targetSlot, setTargetSlot] = useState<number>(1);
  const [newPersonName, setNewPersonName] = useState('');
  const [enrollStep, setEnrollStep] = useState<'form' | 'authorizing' | 'registering' | 'done'>('form');
  const [enrollMessage, setEnrollMessage] = useState('');
  const [enrollError, setEnrollError] = useState('');
  const [deleteLoadingSlot, setDeleteLoadingSlot] = useState<number | null>(null);

  const loadSlots = async () => {
    try {
      const data = await fetchPasskeySlots();
      setSlots(data.slots || []);
      setTotalEnrolled(data.total_enrolled || 0);
      setStepUpRequired(Boolean(data.step_up_required));
    } catch (err) {
      console.warn('Failed to load passkey slots:', err);
    }
  };

  useEffect(() => {
    isPlatformPasskeyAvailable().then(setPasskeyAvailable).catch(() => setPasskeyAvailable(false));
    loadSlots();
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

  const openEnrollModal = (slotNumber: number) => {
    setTargetSlot(slotNumber);
    setNewPersonName(
      slotNumber === 1
        ? 'Safar Hashim (Primary Lead)'
        : slotNumber === 2
        ? 'Researcher 2 (Authorized Chemist)'
        : 'Researcher 3 (Senior Pharmacologist)'
    );
    setEnrollStep('form');
    setEnrollError('');
    setEnrollMessage('');
    setIsEnrollModalOpen(true);
  };

  const startBiometricEnrollment = async () => {
    if (!newPersonName.trim()) {
      setEnrollError('Please enter a name or designation for this authorized slot.');
      return;
    }
    setEnrollError('');

    try {
      // If slots already exist, require existing authorized person to scan fingerprint first
      if (totalEnrolled > 0) {
        setEnrollStep('authorizing');
        setEnrollMessage('Step 1/2: An existing authorized researcher must touch their Mac Touch ID scanner to approve adding this person…');
        await authorizePasskeyEnrollment();
      }

      // Step 2: Register the new person's fingerprint
      setEnrollStep('registering');
      setEnrollMessage(`Step 2/2: ${newPersonName} — Please place your finger on the Mac Touch ID scanner now to register…`);
      await enrollPlatformPasskey(newPersonName.trim(), targetSlot);

      setEnrollStep('done');
      setEnrollMessage(`Fingerprint for "${newPersonName.trim()}" successfully enrolled in Slot #${targetSlot}!`);
      await loadSlots();
      setTimeout(() => {
        setIsEnrollModalOpen(false);
      }, 1800);
    } catch (err: any) {
      setEnrollError(describePasskeyError(err, 'Biometric enrollment failed. Please try again.'));
      setEnrollStep('form');
    }
  };

  const handleDeleteSlot = async (slot: PasskeySlot) => {
    if (!slot.credential_id) return;
    if (
      !window.confirm(
        `Are you sure you want to revoke biometric Touch ID access for "${slot.person_name}" (Slot #${slot.slot})?`
      )
    ) {
      return;
    }

    setDeleteLoadingSlot(slot.slot);
    try {
      await deletePasskeySlot(slot.credential_id);
      await loadSlots();
    } catch (err: any) {
      alert(describePasskeyError(err, 'Failed to remove fingerprint slot.'));
    } finally {
      setDeleteLoadingSlot(null);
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
                  Verified Primary Researcher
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
                  Biometric Access Active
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

      {/* ── 2. Authorized Biometric Access Control (Strict 3-Person Quota) ── */}
      <div className="glass-panel p-6 sm:p-7 space-y-5 border border-emerald-500/20 bg-gradient-to-br from-white via-emerald-50/20 to-teal-50/30">
        <div className="flex flex-col sm:flex-row sm:items-center justify-between gap-3 pb-4 border-b border-gray-100">
          <div className="space-y-1">
            <div className="flex items-center gap-2.5">
              <div className="w-8 h-8 rounded-xl bg-emerald-500/10 text-emerald-700 flex items-center justify-center">
                <Fingerprint className="w-5 h-5 stroke-[2.2]" />
              </div>
              <div>
                <h2 className="text-sm font-bold text-gray-900">Authorized Biometric Access Control</h2>
                <p className="text-[11px] text-gray-500">
                  Strictly limited to a maximum of 3 authorized researchers. Adding a new fingerprint requires biometric approval from an existing authorized person.
                </p>
              </div>
            </div>
          </div>
          <div className="flex items-center gap-2 shrink-0">
            <span className="px-3 py-1 rounded-full text-xs font-bold bg-emerald-100/80 text-emerald-800 border border-emerald-200/80">
              {totalEnrolled} / 3 Slots Occupied
            </span>
          </div>
        </div>

        {/* 3-Slot Grid */}
        <div className="grid grid-cols-1 md:grid-cols-3 gap-4">
          {slots.map((slot) => (
            <div
              key={slot.slot}
              className={`p-4 rounded-2xl border transition-all relative overflow-hidden flex flex-col justify-between ${
                slot.occupied
                  ? 'bg-white/90 border-emerald-500/30 shadow-xs ring-1 ring-emerald-500/10'
                  : 'bg-white/40 border-dashed border-gray-300/90 hover:bg-white/70 hover:border-emerald-400'
              }`}
            >
              <div>
                <div className="flex items-center justify-between gap-2 mb-2.5">
                  <span className="px-2 py-0.5 rounded-md text-[10px] font-extrabold uppercase tracking-wide bg-gray-100 text-gray-700">
                    Slot #{slot.slot}
                  </span>
                  {slot.occupied ? (
                    <span className="inline-flex items-center gap-1 text-[10px] font-bold text-emerald-700 bg-emerald-50 px-2 py-0.5 rounded-full border border-emerald-200/60">
                      <span className="w-1.5 h-1.5 rounded-full bg-emerald-500 animate-pulse" />
                      Active Fingerprint
                    </span>
                  ) : (
                    <span className="text-[10px] font-semibold text-gray-400">Available</span>
                  )}
                </div>

                <div className="space-y-1">
                  <p className="text-xs font-bold text-gray-900 truncate">
                    {slot.occupied ? slot.person_name : `Available Slot #${slot.slot}`}
                  </p>
                  <p className="text-[11px] text-gray-500 leading-snug">
                    {slot.occupied
                      ? `Enrolled: ${slot.created_at ? new Date(slot.created_at).toLocaleDateString() : 'Active'}`
                      : 'Unassigned slot. Click below to add a designated researcher.'}
                  </p>
                </div>
              </div>

              <div className="pt-4 mt-2 border-t border-gray-100/80 flex items-center justify-between">
                {slot.occupied ? (
                  <button
                    type="button"
                    onClick={() => handleDeleteSlot(slot)}
                    disabled={deleteLoadingSlot === slot.slot}
                    className="text-[11px] font-semibold text-gray-400 hover:text-red-600 transition-colors flex items-center gap-1 disabled:opacity-50"
                  >
                    <Trash2 className="w-3 h-3" />
                    {deleteLoadingSlot === slot.slot ? 'Revoking…' : 'Revoke Slot'}
                  </button>
                ) : (
                  <button
                    type="button"
                    onClick={() => openEnrollModal(slot.slot)}
                    disabled={!passkeyAvailable}
                    className="w-full py-1.5 px-3 rounded-xl text-xs font-semibold text-emerald-700 bg-emerald-50 hover:bg-emerald-100/80 border border-emerald-200/70 transition-all flex items-center justify-center gap-1.5"
                  >
                    <Plus className="w-3.5 h-3.5 stroke-[2.5]" />
                    Register Fingerprint
                  </button>
                )}
              </div>
            </div>
          ))}
        </div>

        {/* Step-Up Security Note */}
        <div className="p-3.5 rounded-xl bg-emerald-500/10 border border-emerald-500/20 text-xs text-emerald-900 flex items-start gap-2.5">
          <Shield className="w-4 h-4 text-emerald-700 shrink-0 mt-0.5" />
          <div className="space-y-0.5">
            <p className="font-bold">Biometric Authorization Gate Active</p>
            <p className="text-[11px] text-emerald-800 leading-relaxed">
              Touch ID credentials never transmit raw biometric images. Only registered Apple Secure Enclaves can sign cryptographic session assertions. To register slots #2 or #3, an already authorized person must touch their sensor to grant permission.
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
                  <span className="text-gray-500">Biometric Slots</span>
                  <span className="font-bold text-emerald-700">{totalEnrolled} / 3 Active</span>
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

      {/* ── 4. Step-Up Fingerprint Enrollment Modal ── */}
      {isEnrollModalOpen && (
        <div className="fixed inset-0 z-50 flex items-center justify-center p-4 bg-gray-950/40 backdrop-blur-xs animate-in fade-in">
          <div className="bg-white rounded-3xl p-6 sm:p-7 max-w-md w-full shadow-2xl border border-gray-100 space-y-5 relative">
            <button
              type="button"
              onClick={() => setIsEnrollModalOpen(false)}
              className="absolute top-5 right-5 text-gray-400 hover:text-gray-600 p-1"
            >
              <X className="w-4 h-4" />
            </button>

            <div className="flex items-center gap-3">
              <div className="w-10 h-10 rounded-2xl bg-emerald-500/10 text-emerald-600 flex items-center justify-center">
                <Fingerprint className="w-6 h-6 stroke-[2.2]" />
              </div>
              <div>
                <h3 className="text-base font-bold text-gray-900">Register Biometric Fingerprint</h3>
                <p className="text-xs text-gray-500">Authorized Researcher Slot #{targetSlot}</p>
              </div>
            </div>

            {enrollError && (
              <div className="p-3 rounded-xl bg-red-50 text-red-700 text-xs border border-red-200 flex items-start gap-2">
                <AlertCircle className="w-4 h-4 shrink-0 mt-0.5" />
                <span>{enrollError}</span>
              </div>
            )}

            {enrollStep === 'form' && (
              <div className="space-y-4">
                <div>
                  <label className="text-[11px] font-bold text-gray-500 uppercase tracking-wide block mb-1">
                    Researcher / Person Name
                  </label>
                  <input
                    type="text"
                    autoFocus
                    value={newPersonName}
                    onChange={(e) => setNewPersonName(e.target.value)}
                    placeholder="e.g. Dr. Jane Doe (Co-Investigator)"
                    className="w-full bg-[#fbfbfd] border border-gray-300 rounded-xl px-3.5 py-2.5 text-xs text-gray-900 placeholder-gray-400 focus:outline-none focus:border-emerald-500 focus:ring-4 focus:ring-emerald-500/15 font-semibold"
                  />
                </div>

                {totalEnrolled > 0 && (
                  <div className="p-3 rounded-xl bg-amber-50 border border-amber-200/80 text-amber-900 text-xs space-y-1">
                    <p className="font-bold flex items-center gap-1.5">
                      <Lock className="w-3.5 h-3.5 text-amber-700" />
                      Two-Step Biometric Authorization
                    </p>
                    <p className="text-[11px] text-amber-800 leading-relaxed">
                      1. One of the {totalEnrolled} currently authorized researchers must touch the Mac sensor to approve this addition.
                      <br />
                      2. Then, {newPersonName || 'the new researcher'} will place their finger on the sensor to register.
                    </p>
                  </div>
                )}

                <div className="pt-2 flex items-center justify-end gap-2">
                  <button
                    type="button"
                    onClick={() => setIsEnrollModalOpen(false)}
                    className="px-4 py-2 rounded-xl text-xs font-semibold text-gray-600 hover:bg-gray-100 transition-colors"
                  >
                    Cancel
                  </button>
                  <button
                    type="button"
                    onClick={startBiometricEnrollment}
                    className="px-5 py-2.5 rounded-xl text-xs font-semibold text-white bg-emerald-600 hover:bg-emerald-700 shadow-md shadow-emerald-600/20 transition-all flex items-center gap-1.5 active:scale-98"
                  >
                    <Fingerprint className="w-4 h-4 stroke-[2.2]" />
                    {totalEnrolled > 0 ? 'Authorize & Register' : 'Register Fingerprint'}
                  </button>
                </div>
              </div>
            )}

            {(enrollStep === 'authorizing' || enrollStep === 'registering') && (
              <div className="py-6 text-center space-y-4">
                <div className="relative w-16 h-16 mx-auto flex items-center justify-center">
                  <span className="absolute inset-0 rounded-full bg-emerald-500/20 animate-ping" />
                  <div className="relative w-14 h-14 rounded-full bg-emerald-600 text-white flex items-center justify-center shadow-lg shadow-emerald-600/30">
                    <Fingerprint className="w-7 h-7 stroke-[2.5]" />
                  </div>
                </div>
                <div className="space-y-1.5">
                  <p className="text-sm font-bold text-gray-900">
                    {enrollStep === 'authorizing' ? 'Existing Researcher Approval Required' : 'Scan New Fingerprint'}
                  </p>
                  <p className="text-xs text-gray-500 max-w-xs mx-auto leading-relaxed">
                    {enrollMessage}
                  </p>
                </div>
              </div>
            )}

            {enrollStep === 'done' && (
              <div className="py-6 text-center space-y-3">
                <div className="w-12 h-12 rounded-full bg-emerald-100 text-emerald-700 flex items-center justify-center mx-auto">
                  <CheckCircle2 className="w-6 h-6" />
                </div>
                <p className="text-sm font-bold text-emerald-800">{enrollMessage}</p>
              </div>
            )}
          </div>
        </div>
      )}
    </div>
  );
};

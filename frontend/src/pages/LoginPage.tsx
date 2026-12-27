import React, { useState, useEffect } from 'react';
import { useNavigate, useLocation } from 'react-router-dom';
import { useAppStore } from '@/store/useAppStore';
import {
  authenticateWithPlatformPasskey,
  describePasskeyError,
  isPlatformPasskeyAvailable,
} from '@/services/passkeys';
import apiClient from '@/services/apiClient';
import {
  FlaskConical,
  Eye,
  EyeOff,
  Users,
  MoreHorizontal,
  LayoutGrid,
  AlertCircle,
  Fingerprint,
} from 'lucide-react';

export const LoginPage: React.FC = () => {
  const navigate = useNavigate();
  const location = useLocation();
  const { setAuthenticated } = useAppStore();

  const [username, setUsername] = useState('');
  const [password, setPassword] = useState('');
  const [showPassword, setShowPassword] = useState(false);
  const [error, setError] = useState('');
  const [loading, setLoading] = useState(false);
  const [touchIdAvailable, setTouchIdAvailable] = useState(false);

  const from = (location.state as any)?.from?.pathname;
  const destination = from && from !== '/login' ? from : '/';

  // Automatically open workspace if user is already authenticated
  useEffect(() => {
    let active = true;
    apiClient.get('/auth/session').then(async (data: any) => {
      if (!active) return;
      setAuthenticated(data.authenticated === true);
      if (data.authenticated) navigate(destination, { replace: true });
      if (data.passkeys_enabled) setTouchIdAvailable(await isPlatformPasskeyAvailable());
    }).catch(() => { if (active) setTouchIdAvailable(false); });
    return () => { active = false; };
  }, [navigate, destination, setAuthenticated]);

  const handleSubmit = async (e: React.FormEvent) => {
    e.preventDefault();
    setError('');
    setLoading(true);

    try {
      await apiClient.post('/auth/login', { username, password });
      setAuthenticated(true);
      navigate(destination, { replace: true });
    } catch (loginError) {
      setError(describePasskeyError(loginError, 'Invalid credentials.'));
    } finally {
      setLoading(false);
    }
  };

  // Uses a server-verified discoverable WebAuthn credential. Touch ID remains
  // inside the platform authenticator; this application never receives biometrics.
  const handleTouchIdLogin = async () => {
    setError('');
    setLoading(true);

    try {
      if (!touchIdAvailable) {
        throw new Error('Biometric Touch ID is not supported in this browser environment.');
      }
      await authenticateWithPlatformPasskey();
      setAuthenticated(true);
      navigate(destination, { replace: true });
    } catch (err) {
      setError(describePasskeyError(err, 'Touch ID verification failed. Please enter your password.'));
    } finally {
      setLoading(false);
    }
  };

  // Generate Apple-like radiating animated multi-orbit particle dots
  const renderDotHalo = () => {
    const rings = [
      { radius: 30, count: 20, size: 2.8, orbitClass: 'animate-orbit-1' },
      { radius: 42, count: 26, size: 3.2, orbitClass: 'animate-orbit-2' },
      { radius: 54, count: 32, size: 3.5, orbitClass: 'animate-orbit-3' },
      { radius: 66, count: 38, size: 2.8, orbitClass: 'animate-orbit-4' },
    ];

    const colors = [
      '#10b981', // emerald
      '#06b6d4', // cyan
      '#3b82f6', // blue
      '#8b5cf6', // purple
      '#ec4899', // pink
      '#f59e0b', // amber
      '#10b981',
    ];

    return rings.map((ring, ringIdx) => {
      const ringDots: React.ReactNode[] = [];
      for (let i = 0; i < ring.count; i++) {
        const angle = (i / ring.count) * 2 * Math.PI;
        const x = Math.cos(angle) * ring.radius;
        const y = Math.sin(angle) * ring.radius;
        const color = colors[(i + ringIdx * 3) % colors.length];
        const delay = ((i / ring.count) * 2.5 + ringIdx * 0.4).toFixed(2);

        ringDots.push(
          <span
            key={`dot-${ringIdx}-${i}`}
            className="absolute rounded-full pointer-events-none animate-particle-pulse"
            style={{
              width: `${ring.size}px`,
              height: `${ring.size}px`,
              backgroundColor: color,
              left: `calc(50% + ${x}px - ${ring.size / 2}px)`,
              top: `calc(50% + ${y}px - ${ring.size / 2}px)`,
              boxShadow: `0 0 6px ${color}90`,
              animationDelay: `${delay}s`,
            }}
          />
        );
      }

      return (
        <div
          key={`ring-${ringIdx}`}
          className={`absolute inset-0 flex items-center justify-center pointer-events-none ${ring.orbitClass}`}
        >
          {ringDots}
        </div>
      );
    });
  };

  return (
    <div className="liquid-login h-screen max-h-screen w-full flex flex-col justify-between text-gray-900 font-sans select-none overflow-hidden">
      {/* ── Top Header Navigation Bar ── */}
      <header className="w-full px-6 py-3 flex items-center justify-between shrink-0 z-20">
        <div className="flex items-center gap-2.5">
          <button className="text-gray-500 hover:text-gray-800 p-1.5 rounded-lg hover:bg-black/5 transition-colors">
            <LayoutGrid className="w-4 h-4" />
          </button>
          <div className="flex items-center gap-1.5 font-semibold text-xs tracking-tight text-gray-900">
            <FlaskConical className="w-3.5 h-3.5 text-emerald-600 stroke-[2.5]" />
            <span>Molevia AI</span>
          </div>
        </div>

        <button className="text-gray-400 hover:text-gray-700 p-1.5 rounded-lg hover:bg-black/5 transition-colors">
          <MoreHorizontal className="w-4 h-4" />
        </button>
      </header>

      {/* ── Main Centered Card ── */}
      <main className="flex-1 flex items-center justify-center px-4 py-1 shrink-0 z-10">
        <div className="w-full max-w-[390px] bg-white rounded-3xl border border-black/[0.06] shadow-[0_12px_40px_rgba(0,0,0,0.06)] p-6 sm:p-7 space-y-4">
          
          {/* Apple-style Radiant Animated Dot Ring Graphic */}
          <div className="relative w-36 h-36 mx-auto flex items-center justify-center">
            {/* Ambient Multi-Color Glowing Aura */}
            <div className="absolute inset-2 rounded-full bg-gradient-to-tr from-emerald-400/20 via-teal-400/15 to-purple-400/15 blur-xl animate-halo-glow pointer-events-none" />

            {/* Layered Orbiting Animated Particle Halo */}
            {renderDotHalo()}

            {/* Central Molecule Logo with Floating Micro-Animation */}
            <div className="w-11 h-11 rounded-full bg-white shadow-[0_4px_16px_rgba(0,0,0,0.09)] border border-gray-100/90 flex items-center justify-center relative z-10 animate-float-emblem">
              <FlaskConical className="w-5 h-5 text-gray-900 stroke-[2.2]" />
            </div>
          </div>

          {/* Heading */}
          <div className="text-center">
            <h1 className="text-xl font-bold text-gray-900 tracking-tight">
              Sign in with Molevia Account
            </h1>
          </div>

          {/* Error Message */}
          {error && (
            <div className="p-2.5 bg-red-50 border border-red-200/80 rounded-xl text-xs text-red-800 flex items-start gap-1.5 animate-fadeIn">
              <AlertCircle className="w-3.5 h-3.5 text-red-600 shrink-0 mt-0.5" />
              <span>{error}</span>
            </div>
          )}

          {/* Sign-in Form */}
          <form onSubmit={handleSubmit} className="space-y-3">
            {/* Username Input */}
            <div>
              <input
                type="text"
                autoFocus
                required
                value={username}
                onChange={(e) => setUsername(e.target.value)}
                placeholder="Email, Username, or Researcher ID"
                className="w-full bg-[#fbfbfd] border border-gray-300/80 rounded-xl px-3.5 py-2.5 text-xs text-gray-900 placeholder-gray-400 focus:outline-none focus:bg-white focus:border-emerald-500 focus:ring-4 focus:ring-emerald-500/15 transition-all font-normal"
              />
            </div>

            {/* Password Input */}
            <div className="relative">
              <input
                type={showPassword ? 'text' : 'password'}
                required
                value={password}
                onChange={(e) => setPassword(e.target.value)}
                placeholder="Password"
                className="w-full bg-[#fbfbfd] border border-gray-300/80 rounded-xl pl-3.5 pr-10 py-2.5 text-xs text-gray-900 placeholder-gray-400 focus:outline-none focus:bg-white focus:border-emerald-500 focus:ring-4 focus:ring-emerald-500/15 transition-all font-normal"
              />
              <button
                type="button"
                onClick={() => setShowPassword(!showPassword)}
                className="absolute right-3 top-1/2 -translate-y-1/2 text-gray-400 hover:text-gray-600 transition-colors p-0.5"
              >
                {showPassword ? <EyeOff className="w-3.5 h-3.5" /> : <Eye className="w-3.5 h-3.5" />}
              </button>
            </div>

            {/* Privacy & Research Security Information */}
            <div className="pt-1 flex items-start gap-2 text-[10px] text-gray-500 leading-snug text-left">
              <div className="w-4 h-4 rounded-full bg-emerald-500/15 flex items-center justify-center shrink-0 mt-0.5 text-emerald-700">
                <Users className="w-2.5 h-2.5" />
              </div>
              <p>
                Your Molevia Account is used to sign in securely and access computational experiments. Data is processed locally.{' '}
                <span className="text-emerald-700 hover:underline cursor-pointer">
                  See how your data is managed…
                </span>
              </p>
            </div>

            {/* Action Buttons */}
            <div className="pt-2 space-y-2">
              <button
                type="submit"
                disabled={loading || !username.trim() || !password.trim()}
                className="w-full py-2.5 px-4 rounded-xl text-xs font-semibold text-white bg-emerald-600 hover:bg-emerald-700 active:bg-emerald-800 disabled:opacity-40 shadow-md shadow-emerald-600/20 transition-all flex items-center justify-center gap-2 active:scale-[0.99]"
              >
                {loading ? 'Signing in…' : 'Continue'}
              </button>

              {/* Mac Touch ID Fingerprint Button */}
              {touchIdAvailable && (
                <button
                  type="button"
                  onClick={handleTouchIdLogin}
                  disabled={loading}
                  className="w-full py-2 px-4 rounded-xl text-xs font-semibold text-gray-700 bg-white hover:bg-gray-50 border border-gray-200/90 transition-all flex items-center justify-center gap-2 shadow-2xs active:scale-[0.99]"
                >
                  <Fingerprint className="w-4 h-4 text-emerald-600 stroke-[2.2]" />
                  <span>Sign in with Touch ID</span>
                </button>
              )}
            </div>

            <p className="text-[10px] text-center text-gray-400 pt-0.5">
              Requires authorized researcher access.
            </p>
          </form>
        </div>
      </main>

      {/* ── Footer ── */}
      <footer className="w-full py-2.5 text-center text-gray-400 shrink-0 z-10 border-t border-black/[0.04]">
        <div className="flex items-center justify-center gap-3 flex-wrap text-[10.5px]">
          <span>Copyright © 2026 Molevia AI Inc. All rights reserved.</span>
          <span className="text-gray-300">•</span>
          <span className="hover:underline cursor-pointer">Privacy Policy</span>
          <span className="text-gray-300">•</span>
          <span className="hover:underline cursor-pointer">Terms of Use</span>
          <span className="text-gray-300">•</span>
          <span className="hover:underline cursor-pointer">Security Compliance</span>
        </div>
      </footer>
    </div>
  );
};

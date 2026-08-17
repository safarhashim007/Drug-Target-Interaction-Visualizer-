import React, { useEffect, useState } from 'react';

interface SplashScreenProps {
  onComplete?: () => void;
  durationMs?: number;
}

export const SplashScreen: React.FC<SplashScreenProps> = ({
  onComplete,
  durationMs = 2100,
}) => {
  const [progress, setProgress] = useState(0);
  const [isFading, setIsFading] = useState(false);
  const [isDone, setIsDone] = useState(false);

  useEffect(() => {
    // Check if user prefers reduced motion
    const prefersReducedMotion = window.matchMedia('(prefers-reduced-motion: reduce)').matches;
    if (prefersReducedMotion) {
      setProgress(100);
      setIsDone(true);
      onComplete?.();
      return;
    }

    const startTime = performance.now();
    let animationFrameId: number;

    const updateProgress = (now: number) => {
      const elapsed = now - startTime;
      const progressPercent = Math.min(100, (elapsed / (durationMs - 350)) * 100);
      
      // Smooth cubic ease-out
      const easedProgress = Math.min(
        100,
        100 * (1 - Math.pow(1 - progressPercent / 100, 2.5))
      );
      
      setProgress(easedProgress);

      if (elapsed < durationMs - 350) {
        animationFrameId = requestAnimationFrame(updateProgress);
      } else {
        setProgress(100);
        setIsFading(true);
        setTimeout(() => {
          setIsDone(true);
          onComplete?.();
        }, 400);
      }
    };

    animationFrameId = requestAnimationFrame(updateProgress);

    return () => {
      cancelAnimationFrame(animationFrameId);
    };
  }, [durationMs, onComplete]);

  if (isDone) return null;

  return (
    <div
      className={`fixed inset-0 z-50 flex flex-col justify-between items-center bg-[#f4f8f7] select-none overflow-hidden transition-all duration-500 ease-out ${
        isFading ? 'opacity-0 scale-[1.02] pointer-events-none' : 'opacity-100 scale-100'
      }`}
      style={{
        backgroundImage: `
          radial-gradient(circle at 15% 15%, rgba(16, 185, 129, 0.12) 0%, transparent 45%),
          radial-gradient(circle at 85% 25%, rgba(6, 182, 212, 0.10) 0%, transparent 40%),
          radial-gradient(circle at 50% 85%, rgba(16, 185, 129, 0.08) 0%, transparent 50%)
        `,
      }}
    >
      {/* ── Background Subtle Floating Molecular Geometry ── */}
      <div className="absolute inset-0 pointer-events-none overflow-hidden">
        {/* Floating Hexagonal Ring 1 */}
        <svg
          className="absolute top-[12%] left-[8%] w-32 h-32 text-emerald-500/10 animate-float-slow"
          viewBox="0 0 100 100"
          fill="none"
          stroke="currentColor"
          strokeWidth="1.2"
        >
          <polygon points="50,5 90,27.5 90,72.5 50,95 10,72.5 10,27.5" />
          <circle cx="50" cy="5" r="3" fill="currentColor" />
          <circle cx="90" cy="27.5" r="3" fill="currentColor" />
          <circle cx="90" cy="72.5" r="3" fill="currentColor" />
          <circle cx="50" cy="95" r="3" fill="currentColor" />
          <circle cx="10" cy="72.5" r="3" fill="currentColor" />
          <circle cx="10" cy="27.5" r="3" fill="currentColor" />
        </svg>

        {/* Floating Benzene Molecule 2 */}
        <svg
          className="absolute bottom-[16%] right-[10%] w-44 h-44 text-teal-600/10 animate-float-reverse"
          viewBox="0 0 100 100"
          fill="none"
          stroke="currentColor"
          strokeWidth="1"
        >
          <polygon points="50,10 85,30 85,70 50,90 15,70 15,30" />
          <polygon points="50,22 75,36 75,64 50,78 25,64 25,36" strokeDasharray="3 3" />
          <circle cx="50" cy="10" r="2.5" fill="currentColor" />
          <circle cx="85" cy="30" r="2.5" fill="currentColor" />
          <circle cx="85" cy="70" r="2.5" fill="currentColor" />
          <circle cx="50" cy="90" r="2.5" fill="currentColor" />
          <circle cx="15" cy="70" r="2.5" fill="currentColor" />
          <circle cx="15" cy="30" r="2.5" fill="currentColor" />
        </svg>

        {/* Molecular Nodes 3 */}
        <svg
          className="absolute top-[28%] right-[16%] w-24 h-24 text-emerald-400/15 animate-float-slow"
          viewBox="0 0 80 80"
          fill="none"
          stroke="currentColor"
          strokeWidth="1.2"
        >
          <line x1="20" y1="40" x2="60" y2="20" />
          <line x1="60" y1="20" x2="60" y2="60" />
          <circle cx="20" cy="40" r="4" fill="currentColor" />
          <circle cx="60" cy="20" r="4" fill="currentColor" />
          <circle cx="60" cy="60" r="4" fill="currentColor" />
        </svg>
      </div>

      {/* ── Top Spacer ── */}
      <div className="w-full pt-8 px-8 flex justify-end opacity-0">
        <span className="text-xs">Molevia</span>
      </div>

      {/* ── Centerpiece: Wordmark, Molecule Icon, Tagline & Progress Bar ── */}
      <div className="relative z-10 flex flex-col items-center justify-center text-center px-6 max-w-lg mx-auto space-y-6">
        
        {/* Glowing Liquid Glass Molecular Icon */}
        <div className="relative flex items-center justify-center mb-1">
          {/* Ambient Liquid Halo */}
          <div className="absolute w-28 h-28 bg-gradient-to-tr from-emerald-400/25 via-teal-400/20 to-cyan-300/20 rounded-full blur-2xl animate-halo-glow pointer-events-none" />

          {/* Frosted Glass Icon Badge */}
          <div className="w-14 h-14 rounded-2xl bg-white/80 backdrop-blur-xl border border-white/95 shadow-[0_8px_30px_rgba(5,150,105,0.12)] flex items-center justify-center relative z-10 animate-float-emblem">
            <svg
              className="w-7 h-7 text-emerald-600 stroke-[2.2]"
              viewBox="0 0 24 24"
              fill="none"
              stroke="currentColor"
              strokeLinecap="round"
              strokeLinejoin="round"
            >
              {/* Molecular Structure with Nodes */}
              <circle cx="12" cy="5" r="2.5" fill="#10b981" />
              <circle cx="5" cy="17" r="2.5" fill="#10b981" />
              <circle cx="19" cy="17" r="2.5" fill="#10b981" />
              <circle cx="12" cy="12" r="1.5" fill="#047857" />
              <path d="M12 7.5v3M10.8 13l-4.3 3M13.2 13l4.3 3" />
            </svg>
          </div>
        </div>

        {/* Brand Wordmark: "Molevia AI" */}
        <div className="space-y-1">
          <h1 className="text-4xl sm:text-5xl font-black tracking-tight text-gray-900 flex items-center justify-center gap-2.5 font-sans">
            <span className="text-[#0f172a] drop-shadow-2xs">Molevia</span>
            <span className="bg-gradient-to-r from-emerald-600 via-emerald-500 to-teal-500 bg-clip-text text-transparent drop-shadow-2xs">
              AI
            </span>
          </h1>

          {/* Tagline */}
          <p className="text-[10px] sm:text-[11px] font-extrabold uppercase tracking-[0.24em] text-emerald-800/80 pt-1">
            AI-Powered Drug Discovery & Molecular Intelligence
          </p>
        </div>

        {/* Thin Animated Emerald Loading Bar */}
        <div className="w-56 sm:w-64 pt-2">
          <div className="h-[3px] w-full bg-emerald-950/10 rounded-full overflow-hidden relative shadow-inner">
            <div
              className="h-full bg-gradient-to-r from-emerald-500 via-teal-400 to-emerald-400 rounded-full transition-all duration-75 ease-out relative shadow-[0_0_8px_rgba(16,185,129,0.8)]"
              style={{ width: `${progress}%` }}
            >
              {/* Glowing Lead Particle */}
              <span className="absolute right-0 top-1/2 -translate-y-1/2 w-2 h-2 bg-white rounded-full shadow-[0_0_6px_#10b981]" />
            </div>
          </div>
        </div>
      </div>

      {/* ── Bottom Discover Bar ── */}
      <footer className="w-full pb-8 pt-4 text-center z-10">
        <p className="text-[10px] sm:text-[10.5px] font-bold uppercase tracking-[0.32em] text-gray-400/90">
          ANALYZE <span className="text-emerald-500/60">·</span> PREDICT <span className="text-emerald-500/60">·</span> VISUALIZE <span className="text-emerald-500/60">·</span> DISCOVER
        </p>
      </footer>
    </div>
  );
};

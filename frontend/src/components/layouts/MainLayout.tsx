import React, { useEffect, useState, useRef } from 'react';
import { Outlet, useNavigate } from 'react-router-dom';
import { Sidebar } from './Sidebar';
import { Bell, Settings } from 'lucide-react';
import { useAppStore } from '@/store/useAppStore';

export const MainLayout: React.FC = () => {
  const navigate = useNavigate();
  const { notifications } = useAppStore();
  const unreadCount = notifications.filter((n) => !n.read).length;
  const [isScrolled, setIsScrolled] = useState(false);
  const mainRef = useRef<HTMLElement>(null);

  useEffect(() => {
    document.documentElement.classList.remove('dark');
  }, []);

  const handleScroll = () => {
    if (mainRef.current) {
      setIsScrolled(mainRef.current.scrollTop > 20);
    }
  };

  return (
    <div className="flex min-h-screen bg-[#f8f9fa] text-gray-900">
      <Sidebar />
      <div className="flex-1 flex flex-col min-w-0 h-screen overflow-hidden relative">
        {/* Top Blending Gradient Bar — creates a soft dissolving effect as content scrolls up */}
        <div className="absolute top-0 left-0 right-0 h-16 top-blend-gradient z-20" />

        {/* Top Floating Control Bar — smoothly disappears when scrolled */}
        <header className="px-6 pt-3.5 pb-1 flex items-center justify-end select-none shrink-0 z-30 relative">
          <div
            className={`flex items-center gap-1 bg-white/90 backdrop-blur-xl border border-white/95 rounded-full px-2 py-1 floating-pill transition-all duration-300 ease-out ${
              isScrolled
                ? 'opacity-0 -translate-y-3 pointer-events-none scale-95'
                : 'opacity-100 translate-y-0 scale-100'
            }`}
          >
            <button
              onClick={() => navigate('/notifications')}
              className="relative w-8 h-8 flex items-center justify-center rounded-full text-gray-500 hover:text-gray-800 hover:bg-gray-100/70 transition-colors"
              aria-label="Notifications"
            >
              <Bell className="w-4 h-4 stroke-[1.75]" />
              {unreadCount > 0 && (
                <span className="absolute top-1.5 right-1.5 w-1.5 h-1.5 bg-emerald-500 rounded-full ring-2 ring-white animate-pulse" />
              )}
            </button>
            <button
              onClick={() => navigate('/settings')}
              className="w-8 h-8 flex items-center justify-center rounded-full text-gray-500 hover:text-gray-800 hover:bg-gray-100/70 transition-colors"
              aria-label="Settings"
            >
              <Settings className="w-4 h-4 stroke-[1.75]" />
            </button>
            <div
              onClick={() => navigate('/profile')}
              className="w-8 h-8 rounded-full bg-emerald-950 text-emerald-200 font-bold text-xs flex items-center justify-center border border-emerald-700/60 shadow-xs cursor-pointer ml-0.5 hover:ring-2 hover:ring-emerald-500/40 transition-all"
              title="Researcher Profile"
            >
              SH
            </div>
          </div>
        </header>

        {/* Main Content Area */}
        <main
          ref={mainRef}
          onScroll={handleScroll}
          className="flex-1 px-6 pt-2 pb-8 overflow-y-auto max-w-[1600px] w-full mx-auto"
        >
          <Outlet />
        </main>
      </div>
    </div>
  );
};

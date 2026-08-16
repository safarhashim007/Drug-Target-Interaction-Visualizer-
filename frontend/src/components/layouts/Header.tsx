import React from 'react';
import { useNavigate } from 'react-router-dom';
import { Bell, Settings } from 'lucide-react';

export const Header: React.FC = () => {
  const navigate = useNavigate();

  return (
    <header className="h-14 frosted-header px-6 flex items-center justify-end sticky top-0 z-30 select-none">
      {/* Right: Actions */}
      <div className="flex items-center gap-2">
        <button
          className="relative w-8 h-8 flex items-center justify-center rounded-full text-gray-500 hover:text-gray-800 hover:bg-white/80 transition-colors"
          aria-label="Notifications"
        >
          <Bell className="w-4 h-4 stroke-[1.75]" />
          <span className="absolute top-1.5 right-1.5 w-1.5 h-1.5 bg-emerald-500 rounded-full ring-2 ring-white" />
        </button>
        <button
          onClick={() => navigate('/settings')}
          className="w-8 h-8 flex items-center justify-center rounded-full text-gray-500 hover:text-gray-800 hover:bg-white/80 transition-colors"
          aria-label="Settings"
        >
          <Settings className="w-4 h-4 stroke-[1.75]" />
        </button>
        <div className="w-8 h-8 rounded-full bg-emerald-950 text-emerald-200 font-bold text-xs flex items-center justify-center border border-emerald-700/60 shadow-xs cursor-pointer ml-1">
          SH
        </div>
      </div>
    </header>
  );
};

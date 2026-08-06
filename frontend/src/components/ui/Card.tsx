import React from 'react';

interface CardProps {
  children: React.ReactNode;
  className?: string;
  title?: string;
  subtitle?: string;
  action?: React.ReactNode;
}

export const Card: React.FC<CardProps> = ({ children, className = '', title, subtitle, action }) => {
  return (
    <div className={`bg-[#111827] border border-white/[0.06] rounded-xl p-5 shadow-sm transition-all duration-200 ${className}`}>
      {(title || subtitle || action) && (
        <div className="flex justify-between items-start mb-4 pb-3 border-b border-white/5">
          <div>
            {title && <h3 className="text-sm font-semibold text-white tracking-tight">{title}</h3>}
            {subtitle && <p className="text-xs text-gray-400 mt-0.5">{subtitle}</p>}
          </div>
          {action && <div>{action}</div>}
        </div>
      )}
      {children}
    </div>
  );
};

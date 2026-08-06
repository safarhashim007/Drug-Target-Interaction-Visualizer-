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
    <div className={`bg-white border border-gray-200 rounded-xl p-5 shadow-xs transition-all duration-200 ${className}`}>
      {(title || subtitle || action) && (
        <div className="flex justify-between items-start mb-4 pb-3 border-b border-gray-100">
          <div>
            {title && <h3 className="text-sm font-bold text-gray-900 tracking-tight">{title}</h3>}
            {subtitle && <p className="text-xs text-gray-500 mt-0.5">{subtitle}</p>}
          </div>
          {action && <div>{action}</div>}
        </div>
      )}
      {children}
    </div>
  );
};

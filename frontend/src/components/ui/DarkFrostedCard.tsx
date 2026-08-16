import React from 'react';

interface DarkFrostedCardProps {
  children: React.ReactNode;
  className?: string;
  glow?: boolean;
  title?: string;
  subtitle?: string;
  badge?: React.ReactNode;
  action?: React.ReactNode;
}

export const DarkFrostedCard: React.FC<DarkFrostedCardProps> = ({
  children,
  className = '',
  glow = false,
  title,
  subtitle,
  badge,
  action,
}) => {
  return (
    <div className={`dark-frosted-card ${glow ? 'emerald-glow' : ''} p-5 ${className}`}>
      {(title || subtitle || badge || action) && (
        <div className="flex items-start justify-between gap-4 mb-4 pb-3 border-b border-white/10">
          <div>
            <div className="flex items-center gap-2">
              {title && <h3 className="dark-frosted-title text-sm">{title}</h3>}
              {badge && <div>{badge}</div>}
            </div>
            {subtitle && <p className="dark-frosted-subtitle mt-0.5">{subtitle}</p>}
          </div>
          {action && <div>{action}</div>}
        </div>
      )}
      {children}
    </div>
  );
};

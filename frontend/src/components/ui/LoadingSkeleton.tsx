import React from 'react';

interface LoadingSkeletonProps {
  className?: string;
  rows?: number;
}

export const LoadingSkeleton: React.FC<LoadingSkeletonProps> = ({ className = 'h-24', rows = 1 }) => {
  return (
    <div className="space-y-3">
      {Array.from({ length: rows }).map((_, i) => (
        <div
          key={i}
          className={`bg-slate-800/40 border border-slate-700/30 rounded-xl animate-pulse ${className}`}
        />
      ))}
    </div>
  );
};

import React, { useState } from 'react';
import { useNavigate } from 'react-router-dom';
import { useAppStore, NotificationItem } from '@/store/useAppStore';
import {
  Bell,
  CheckCircle2,
  AlertTriangle,
  FileText,
  Target,
  Sparkles,
  Check,
  Trash2,
  ArrowRight,
  Clock,
  Filter,
} from 'lucide-react';

export const NotificationsPage: React.FC = () => {
  const navigate = useNavigate();
  const {
    notifications,
    markNotificationRead,
    markAllNotificationsRead,
    clearNotifications,
  } = useAppStore();

  const [activeFilter, setActiveFilter] = useState<'all' | 'unread' | 'screening' | 'alert' | 'report'>('all');

  const unreadCount = notifications.filter((n) => !n.read).length;

  const filteredNotifications = notifications.filter((item) => {
    if (activeFilter === 'unread') return !item.read;
    if (activeFilter === 'screening') return item.type === 'screening' || item.type === 'docking';
    if (activeFilter === 'alert') return item.type === 'alert';
    if (activeFilter === 'report') return item.type === 'report';
    return true;
  });

  const getIcon = (type: NotificationItem['type']) => {
    switch (type) {
      case 'screening':
        return <Target className="w-4 h-4 text-emerald-600" />;
      case 'alert':
        return <AlertTriangle className="w-4 h-4 text-amber-600" />;
      case 'docking':
        return <Sparkles className="w-4 h-4 text-teal-600" />;
      case 'report':
        return <FileText className="w-4 h-4 text-blue-600" />;
      case 'system':
      default:
        return <CheckCircle2 className="w-4 h-4 text-emerald-600" />;
    }
  };

  const getBadgeStyle = (type: NotificationItem['type']) => {
    switch (type) {
      case 'screening':
        return 'bg-emerald-500/10 text-emerald-800 border-emerald-500/20';
      case 'alert':
        return 'bg-amber-500/10 text-amber-800 border-amber-500/20';
      case 'docking':
        return 'bg-teal-500/10 text-teal-800 border-teal-500/20';
      case 'report':
        return 'bg-blue-500/10 text-blue-800 border-blue-500/20';
      case 'system':
      default:
        return 'bg-slate-500/10 text-slate-700 border-slate-500/20';
    }
  };

  return (
    <div className="space-y-6 pb-12 max-w-4xl mx-auto">
      {/* ── 1. Header Card ── */}
      <div className="glass-panel p-6 space-y-4">
        <div className="flex flex-col sm:flex-row sm:items-center justify-between gap-4">
          <div className="flex items-center gap-3">
            <div className="w-10 h-10 rounded-xl bg-gradient-to-br from-emerald-600 to-teal-500 flex items-center justify-center text-white shadow-md shadow-emerald-600/20">
              <Bell className="w-5 h-5 stroke-[2]" />
            </div>
            <div>
              <div className="flex items-center gap-2">
                <h1 className="text-lg font-bold text-gray-900 tracking-tight">Notification Center</h1>
                {unreadCount > 0 && (
                  <span className="px-2 py-0.5 rounded-full bg-emerald-500 text-white text-[11px] font-bold">
                    {unreadCount} new
                  </span>
                )}
              </div>
              <p className="text-xs text-gray-500 mt-0.5">
                Real-time activity feed from computational docking, virtual screens, and ADMET predictors.
              </p>
            </div>
          </div>

          {/* Action Buttons */}
          <div className="flex items-center gap-2">
            {unreadCount > 0 && (
              <button
                onClick={markAllNotificationsRead}
                className="px-3 py-1.5 rounded-xl text-xs font-semibold text-emerald-800 bg-emerald-50 hover:bg-emerald-100/80 border border-emerald-200/80 transition-colors flex items-center gap-1.5"
              >
                <Check className="w-3.5 h-3.5" />
                Mark all as read
              </button>
            )}
            {notifications.length > 0 && (
              <button
                onClick={clearNotifications}
                className="px-3 py-1.5 rounded-xl text-xs font-semibold text-gray-600 hover:text-red-700 hover:bg-red-50/80 border border-gray-200/80 transition-colors flex items-center gap-1.5"
              >
                <Trash2 className="w-3.5 h-3.5" />
                Clear
              </button>
            )}
          </div>
        </div>

        {/* Filter Pills */}
        <div className="flex items-center gap-2 pt-2 border-t border-gray-100 overflow-x-auto pb-1">
          <span className="text-[11px] font-bold text-gray-400 uppercase tracking-wider flex items-center gap-1 mr-1">
            <Filter className="w-3 h-3" /> Filter:
          </span>
          {(
            [
              { id: 'all', label: 'All Activity' },
              { id: 'unread', label: `Unread (${unreadCount})` },
              { id: 'screening', label: 'Screening & Docking' },
              { id: 'alert', label: 'ADMET Alerts' },
              { id: 'report', label: 'Research Reports' },
            ] as const
          ).map((tab) => (
            <button
              key={tab.id}
              onClick={() => setActiveFilter(tab.id)}
              className={`px-3 py-1 rounded-full text-xs font-medium transition-all ${
                activeFilter === tab.id
                  ? 'bg-emerald-600 text-white font-semibold shadow-xs'
                  : 'bg-white/80 text-gray-600 hover:bg-gray-100 border border-gray-200/60'
              }`}
            >
              {tab.label}
            </button>
          ))}
        </div>
      </div>

      {/* ── 2. Notifications List ── */}
      {filteredNotifications.length === 0 ? (
        <div className="glass-panel p-12 text-center space-y-3">
          <div className="w-12 h-12 rounded-full bg-emerald-50 text-emerald-600 mx-auto flex items-center justify-center">
            <CheckCircle2 className="w-6 h-6" />
          </div>
          <h3 className="text-sm font-bold text-gray-900">No active notifications</h3>
          <p className="text-xs text-gray-500 max-w-sm mx-auto">
            Notifications will automatically appear as you perform molecular analyses, target screenings, docking, and report generations.
          </p>
        </div>
      ) : (
        <div className="space-y-3">
          {filteredNotifications.map((item) => (
            <div
              key={item.id}
              className={`glass-panel p-4 transition-all duration-200 hover:shadow-md flex flex-col sm:flex-row sm:items-center justify-between gap-4 ${
                !item.read ? 'border-emerald-500/30 bg-white/95' : 'bg-white/75 opacity-90'
              }`}
            >
              <div className="flex items-start gap-3.5 min-w-0">
                <div className="mt-0.5 w-8 h-8 rounded-xl bg-gray-50 border border-gray-200/80 flex items-center justify-center shrink-0">
                  {getIcon(item.type)}
                </div>
                <div className="space-y-1 min-w-0">
                  <div className="flex items-center gap-2 flex-wrap">
                    <span className="text-xs font-bold text-gray-900 tracking-tight">{item.title}</span>
                    <span className={`px-2 py-0.5 rounded-md text-[10px] font-bold border uppercase tracking-wider ${getBadgeStyle(item.type)}`}>
                      {item.type}
                    </span>
                    {!item.read && (
                      <span className="w-2 h-2 rounded-full bg-emerald-500 shrink-0" />
                    )}
                  </div>
                  <p className="text-xs text-gray-600 leading-relaxed">{item.description}</p>
                  <div className="flex items-center gap-1.5 text-[11px] text-gray-400 font-medium pt-0.5">
                    <Clock className="w-3 h-3" />
                    <span>{item.timestamp}</span>
                  </div>
                </div>
              </div>

              {/* Actions */}
              <div className="flex items-center gap-2 self-end sm:self-center shrink-0">
                {item.actionPath && (
                  <button
                    onClick={() => navigate(item.actionPath!)}
                    className="px-3 py-1.5 rounded-xl bg-emerald-600 hover:bg-emerald-700 text-white text-xs font-semibold shadow-xs flex items-center gap-1 transition-all"
                  >
                    <span>{item.actionLabel || 'View'}</span>
                    <ArrowRight className="w-3 h-3" />
                  </button>
                )}
                <button
                  onClick={() => markNotificationRead(item.id)}
                  title={item.read ? 'Mark as unread' : 'Mark as read'}
                  className="w-7 h-7 rounded-lg text-gray-400 hover:text-gray-700 hover:bg-gray-100 flex items-center justify-center transition-colors"
                >
                  <Check className="w-3.5 h-3.5" />
                </button>
              </div>
            </div>
          ))}
        </div>
      )}
    </div>
  );
};

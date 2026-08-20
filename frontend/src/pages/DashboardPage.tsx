import React, { useState, useRef } from 'react';
import { useAppStore, ReportType } from '@/store/useAppStore';
import { useNavigate } from 'react-router-dom';
import apiClient from '@/services/apiClient';
import { MolViewer, MolViewerHandle } from '@/components/ui/MolViewer';
import {
  FlaskConical,
  Sparkles,
  Search,
  CheckCircle2,
  AlertCircle,
  Clock,
  ArrowRight,
  Atom,
  Target,
  FileText,
  Zap,
  MoreVertical,
  Maximize2,
  Download,
  RotateCcw,
  ZoomIn,
  ZoomOut,
  Shield,
  Layers,
  ChevronDown,
  Scale,
  Database,
  Droplet,
  Check,
  Radio,
  Dna,
  Box,
  Play,
  Pause,
  Camera,
  Plus,
  X,
} from 'lucide-react';

import { MoleviaIntelligencePanel } from '@/components/ui/MoleviaIntelligencePanel';
import { CandidateComparisonModal } from '@/components/ui/CandidateComparisonModal';

const TARGET_PRESETS = ['EGFR', 'TP53', 'DRD2', 'HER2', 'ACE2', 'BRAF', 'COX2'];

export const DashboardPage: React.FC = () => {
  const {
    smilesInput,
    setSmilesInput,
    targetInput,
    setTargetInput,
    recentSearches,
    generateReport,
    selectedReportType,
    setSelectedReportType,
    recordAnalysis,
  } = useAppStore();

  const navigate = useNavigate();
  const molViewerRef = useRef<MolViewerHandle>(null);

  const [analysisResult, setAnalysisResult] = useState<any>(null);
  const [loading, setLoading] = useState(false);
  const [elapsed, setElapsed] = useState(0);
  const [resultsCount, setResultsCount] = useState(0);
  const [errorMessage, setErrorMessage] = useState('');
  const [viewerTab, setViewerTab] = useState<'2d' | '3d' | 'surface' | 'pocket'>('3d');
  const [viewerStyle, setViewerStyle] = useState<'stick' | 'sphere' | 'cartoon'>('stick');
  const [isSpinning, setIsSpinning] = useState(false);
  const [quickTargets, setQuickTargets] = useState<string[]>(['EGFR', 'TP53', 'DRD2', 'HER2', 'ACE2', 'BRAF', 'COX2']);
  const [isAddingTarget, setIsAddingTarget] = useState(false);
  const [customTargetVal, setCustomTargetVal] = useState('');
  const [isComparisonOpen, setIsComparisonOpen] = useState(false);

  const handleAddTarget = (e?: React.FormEvent) => {
    if (e) e.preventDefault();
    const trimmed = customTargetVal.trim().toUpperCase();
    if (trimmed) {
      if (!quickTargets.includes(trimmed)) {
        setQuickTargets((prev) => [...prev, trimmed]);
      }
      setTargetInput(trimmed);
      setCustomTargetVal('');
      setIsAddingTarget(false);
    } else {
      setIsAddingTarget(false);
    }
  };

  const executeAnalysis = async () => {
    if (!smilesInput.trim()) return;

    setLoading(true);
    setErrorMessage('');
    const startTime = performance.now();

    try {
      const result: any = await apiClient.post('/analyze', {
        smiles: smilesInput.trim(),
        target_symbol: targetInput.trim() || 'COX-2',
      });

      const totalElapsed = (performance.now() - startTime) / 1000;
      setElapsed(totalElapsed);
      setResultsCount(result?.descriptors ? Object.keys(result.descriptors).length : 12);
      setAnalysisResult(result);
      // Keep a usable context even when an upstream provider does not return a canonical SMILES.
      setSmilesInput(result?.smiles || smilesInput.trim());
      setTargetInput(targetInput.trim() || 'COX-2');
      recordAnalysis(result?.name || smilesInput, targetInput || 'COX-2');
    } catch (err: any) {
      let cleanMsg = err?.response?.data?.error || err?.message || 'Failed to complete analysis pipeline.';
      if (cleanMsg.includes('400')) {
        cleanMsg = "Could not resolve compound or target. Please enter a valid name (e.g. Aspirin) or SMILES.";
      }
      setErrorMessage(cleanMsg);
    } finally {
      setLoading(false);
    }
  };

  // ADMET calculations
  const getAdmetStatus = () => {
    if (!analysisResult) return null;
    const mw = analysisResult.descriptors?.mw || analysisResult.mw || 0;
    const logp = analysisResult.descriptors?.logp || analysisResult.logp || 0;
    const hbd = analysisResult.descriptors?.hbd ?? analysisResult.hbd ?? 0;
    const hba = analysisResult.descriptors?.hba ?? analysisResult.hba ?? 0;

    const mwViolated = mw > 500;
    const logpViolated = logp > 5;
    const hbdViolated = hbd > 5;
    const hbaViolated = hba > 10;

    const violations = (mwViolated ? 1 : 0) + (logpViolated ? 1 : 0) + (hbdViolated ? 1 : 0) + (hbaViolated ? 1 : 0);
    const lipinskiPass = violations <= 1;

    let absorption = 'Medium';
    if (logp >= 1 && logp <= 3.5) absorption = 'High';
    else if (logp < 0 || logp > 5) absorption = 'Low';

    const toxicity = logp > 5 || mw > 600 ? 'Medium' : 'Low';

    return { lipinskiPass, violations, absorption, toxicity };
  };

  const desc = analysisResult?.descriptors || {};
  const pub = analysisResult?.pubchem || {};
  const statusInfo = getAdmetStatus();
  const activeTarget = targetInput || 'COX-2';
  const compoundDisplayName = analysisResult?.name || 'Aspirin';
  const compoundSubtitle = pub.iupac_name || 'Acetylsalicylic Acid';

  const handleGenerateReportClick = async () => {
    if (analysisResult) {
      await generateReport(analysisResult, selectedReportType);
    }
    navigate('/reports');
  };

  return (
    <div className="space-y-6 pb-12">
      {/* ── 1. Hero Search & Target Selection Bar ── */}
      <div className="space-y-4">
        {/* Breadcrumb */}
        <div className="flex items-center gap-2 text-xs font-medium text-gray-500">
          <FlaskConical className="w-3.5 h-3.5 text-emerald-600 stroke-[2]" />
          <span>Molevia AI</span>
          <span className="text-gray-300">›</span>
          <span className="text-emerald-800 font-semibold">Analysis Workspace</span>
        </div>

        {/* Search Hero Card */}
        <div className="glass-panel p-5 space-y-4 shadow-sm">
          <div className="grid grid-cols-1 md:grid-cols-12 gap-4 items-end">
            {/* Compound Input */}
            <div className="md:col-span-6 space-y-1.5">
              <label className="text-[10px] font-bold text-gray-400 uppercase tracking-widest">
                Compound (SMILES / Name / InChI)
              </label>
              <input
                type="text"
                value={smilesInput}
                onChange={(e) => setSmilesInput(e.target.value)}
                placeholder="Enter compound name or SMILES..."
                className="w-full bg-white/80 border border-gray-200/90 rounded-xl px-3.5 py-2.5 text-xs text-gray-900 placeholder-gray-400 focus:outline-none focus:bg-white focus:border-emerald-500 focus:ring-2 focus:ring-emerald-500/15 font-sans shadow-2xs transition-all"
              />
            </div>

            {/* Target Protein Input */}
            <div className="md:col-span-4 space-y-1.5">
              <label className="text-[10px] font-bold text-gray-400 uppercase tracking-widest">
                Target Protein (Gene / UniProt / PDB)
              </label>
              <input
                type="text"
                value={targetInput}
                onChange={(e) => setTargetInput(e.target.value.toUpperCase())}
                placeholder="Enter target protein symbol..."
                className="w-full bg-white/80 border border-gray-200/90 rounded-xl px-3.5 py-2.5 text-xs text-gray-900 placeholder-gray-400 focus:outline-none focus:bg-white focus:border-emerald-500 focus:ring-2 focus:ring-emerald-500/15 font-sans uppercase shadow-2xs transition-all"
              />
            </div>

            {/* Analyze Action Button */}
            <div className="md:col-span-2">
              <button
                onClick={executeAnalysis}
                disabled={loading || !smilesInput.trim()}
                className={`w-full py-2.5 px-4 rounded-xl text-xs font-semibold flex items-center justify-center gap-2 transition-all duration-200 shadow-md ${loading
                    ? 'bg-emerald-700/60 text-white cursor-not-allowed'
                    : 'bg-gradient-to-r from-emerald-600 to-teal-600 hover:from-emerald-700 hover:to-teal-700 text-white hover:shadow-emerald-600/25 active:scale-[0.98]'
                  }`}
              >
                <Sparkles className="w-3.5 h-3.5" />
                <span>{loading ? 'Analyzing…' : analysisResult ? 'Re-Analyze' : 'Analyze'}</span>
              </button>
            </div>
          </div>

          {/* Quick Target Chips Row */}
          <div className="flex items-center gap-2 pt-1 flex-wrap">
            <span className="text-[11px] text-gray-400 font-medium">Quick Targets:</span>
            <div className="flex flex-wrap gap-1.5 items-center">
              {quickTargets.map((t) => (
                <button
                  key={t}
                  onClick={() => setTargetInput(t)}
                  className={`px-2.5 py-0.5 rounded-lg text-xs font-mono transition-all ${targetInput === t
                      ? 'bg-emerald-100 text-emerald-900 font-bold border border-emerald-300 shadow-2xs'
                      : 'bg-white/80 hover:bg-white text-gray-600 border border-gray-200/80'
                    }`}
                >
                  {t}
                </button>
              ))}

              {isAddingTarget ? (
                <form onSubmit={handleAddTarget} className="flex items-center gap-1">
                  <input
                    type="text"
                    autoFocus
                    value={customTargetVal}
                    onChange={(e) => setCustomTargetVal(e.target.value.toUpperCase())}
                    onBlur={() => {
                      if (!customTargetVal.trim()) setIsAddingTarget(false);
                    }}
                    onKeyDown={(e) => {
                      if (e.key === 'Escape') setIsAddingTarget(false);
                    }}
                    placeholder="e.g. KRAS"
                    className="w-20 px-2 py-0.5 text-xs font-mono uppercase bg-white border border-emerald-400 rounded-lg focus:outline-none focus:ring-1 focus:ring-emerald-500 text-gray-900 shadow-2xs"
                  />
                  <button
                    type="submit"
                    className="w-5 h-5 rounded-lg bg-emerald-600 hover:bg-emerald-700 text-white flex items-center justify-center text-xs transition-colors"
                    title="Add target"
                  >
                    <Check className="w-3 h-3" />
                  </button>
                  <button
                    type="button"
                    onClick={() => setIsAddingTarget(false)}
                    className="w-5 h-5 rounded-lg bg-gray-100 hover:bg-gray-200 text-gray-500 flex items-center justify-center text-xs transition-colors"
                    title="Cancel"
                  >
                    <X className="w-3 h-3" />
                  </button>
                </form>
              ) : (
                <button
                  onClick={() => setIsAddingTarget(true)}
                  className="px-2 py-0.5 rounded-lg bg-white/80 hover:bg-emerald-50 hover:border-emerald-300 border border-dashed border-gray-300 text-gray-500 hover:text-emerald-700 flex items-center gap-1 text-xs font-medium transition-all"
                  title="Add custom target preset"
                >
                  <Plus className="w-3 h-3" />
                  <span>Add</span>
                </button>
              )}
            </div>
          </div>

          {/* Status Banners */}
          {analysisResult && !loading && (
            <div className="flex items-center gap-3 p-3 bg-emerald-50/80 border border-emerald-200/80 rounded-xl text-xs text-emerald-900 animate-in fade-in">
              <CheckCircle2 className="w-4 h-4 text-emerald-600 shrink-0" />
              <div className="flex items-center gap-2 flex-wrap">
                <span className="font-semibold">Analysis completed successfully</span>
                <span className="text-emerald-700/80 font-mono text-[11px]">
                  Duration: {elapsed.toFixed(1)}s • {resultsCount} predicted targets / descriptors updated
                </span>
              </div>
            </div>
          )}

          {errorMessage && (
            <div className="flex items-center gap-2.5 p-3 bg-red-50/90 border border-red-200 rounded-xl text-xs text-red-800">
              <AlertCircle className="w-4 h-4 text-red-600 shrink-0" />
              <span>{errorMessage}</span>
            </div>
          )}
        </div>
      </div>

      {/* ── 1.5. Molevia Intelligence (MIIS) Panel ── */}
      {analysisResult && analysisResult.miis && (
        <MoleviaIntelligencePanel
          miis={analysisResult.miis}
          onOpenComparison={() => setIsComparisonOpen(true)}
        />
      )}

      {/* ── 2. Main 3-Column Visualizer Section ── */}
      {analysisResult && (
        <div className="space-y-6 animate-in fade-in duration-300">
          <section className="grid grid-cols-1 lg:grid-cols-12 gap-4 items-stretch">

            {/* ── LEFT PANEL: Compound Information (Col 3.5) ── */}
            <div className="lg:col-span-4 glass-panel p-5 flex flex-col justify-between space-y-4">
              <div>
                <div className="flex items-center justify-between pb-3 border-b border-gray-100/80">
                  <div className="flex items-center gap-2">
                    <Atom className="w-4 h-4 text-emerald-600" />
                    <h3 className="text-sm font-bold text-gray-900">Compound Information</h3>
                  </div>
                  <MoreVertical className="w-4 h-4 text-gray-400 cursor-pointer hover:text-gray-600" />
                </div>

                <div className="mt-3">
                  <h4 className="text-lg font-bold text-gray-900 leading-tight">
                    {compoundDisplayName}
                  </h4>
                  <p className="text-xs text-gray-400 mt-0.5 truncate font-normal">
                    {compoundSubtitle}
                  </p>
                </div>

                <div className="grid grid-cols-2 gap-3 mt-4 items-center">
                  {/* Property list */}
                  <div className="space-y-2.5 text-xs">
                    <div>
                      <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide">Molecular Formula</p>
                      <p className="font-mono font-bold text-gray-800 mt-0.5">{pub.formula || desc.formula || 'C9H8O4'}</p>
                    </div>
                    <div>
                      <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide">Molecular Weight</p>
                      <p className="font-mono font-bold text-gray-800 mt-0.5">
                        {desc.mw ? `${Number(desc.mw).toFixed(2)} g/mol` : '180.16 g/mol'}
                      </p>
                    </div>
                    <div>
                      <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide">PubChem CID</p>
                      <p className="font-mono font-bold text-gray-800 mt-0.5">{pub.cid || '2244'}</p>
                    </div>
                    <div>
                      <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide">LogP</p>
                      <p className="font-mono font-bold text-gray-800 mt-0.5">
                        {desc.logp != null ? Number(desc.logp).toFixed(2) : '1.19'}
                      </p>
                    </div>
                    <div>
                      <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide">H-Bond Donors</p>
                      <p className="font-mono font-bold text-gray-800 mt-0.5">{desc.hbd ?? 1}</p>
                    </div>
                    <div>
                      <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide">H-Bond Acceptors</p>
                      <p className="font-mono font-bold text-gray-800 mt-0.5">{desc.hba ?? 4}</p>
                    </div>
                  </div>

                  {/* 2D Structure Box */}
                  <div className="w-full h-56 sm:h-64 bg-white/95 rounded-2xl border border-gray-200/90 shadow-inner flex items-center justify-center p-2 overflow-hidden">
                    {analysisResult.svg2d ? (
                      <div
                        className="w-full h-full flex items-center justify-center [&>svg]:max-h-full [&>svg]:max-w-full [&>svg]:w-full [&>svg]:h-full [&>svg]:scale-135 [&>svg]:origin-center transition-transform"
                        dangerouslySetInnerHTML={{ __html: analysisResult.svg2d }}
                      />
                    ) : (
                      <Atom className="w-12 h-12 text-gray-300 stroke-[1]" />
                    )}
                  </div>
                </div>
              </div>

              {/* Action Buttons */}
              <div className="grid grid-cols-2 gap-2 pt-2 border-t border-gray-100/80">
                <button
                  onClick={() => navigate('/molecular-intelligence')}
                  className="py-2 px-3 bg-white hover:bg-gray-50 border border-gray-200/90 text-gray-700 text-xs font-semibold rounded-xl transition-colors text-center"
                >
                  View Details
                </button>
                <button
                  onClick={() => {
                    const blob = new Blob([analysisResult.smiles], { type: 'text/plain' });
                    const url = URL.createObjectURL(blob);
                    const a = document.createElement('a');
                    a.href = url;
                    a.download = `${compoundDisplayName}_smiles.txt`;
                    a.click();
                  }}
                  className="py-2 px-3 bg-white hover:bg-gray-50 border border-gray-200/90 text-gray-700 text-xs font-semibold rounded-xl transition-colors flex items-center justify-center gap-1.5"
                >
                  <Download className="w-3.5 h-3.5 text-gray-500" />
                  <span>Export Structure</span>
                </button>
              </div>
            </div>

            {/* ── CENTER PANEL: Molecular Structure Viewer (Col 5) ── */}
            <div className="lg:col-span-5 glass-panel p-5 flex flex-col justify-between space-y-3">
              <div>
                <div className="flex items-center justify-between pb-2 border-b border-gray-100/80">
                  <div className="flex items-center gap-2">
                    <Dna className="w-4 h-4 text-emerald-600" />
                    <h3 className="text-sm font-bold text-gray-900">Molecular Structure Viewer</h3>
                  </div>
                  <div className="flex items-center gap-1 text-gray-400">
                    <button
                      onClick={() => molViewerRef.current?.toggleFullscreen()}
                      title="Fullscreen Viewer"
                      className="p-1 rounded hover:bg-gray-100 hover:text-gray-700 transition-colors"
                    >
                      <Maximize2 className="w-3.5 h-3.5" />
                    </button>
                    <button
                      onClick={() => molViewerRef.current?.exportImage(`${compoundDisplayName}_3d.png`)}
                      title="Export Snapshot"
                      className="p-1 rounded hover:bg-gray-100 hover:text-gray-700 transition-colors"
                    >
                      <Download className="w-3.5 h-3.5" />
                    </button>
                  </div>
                </div>

                {/* Segmented Control Mode Pills */}
                <div className="flex items-center gap-1.5 my-3 bg-gray-100/70 p-1 rounded-full w-fit">
                  <button
                    onClick={() => setViewerTab('2d')}
                    className={`segment-btn ${viewerTab === '2d' ? 'segment-btn-active' : 'segment-btn-inactive'}`}
                  >
                    2D
                  </button>
                  <button
                    onClick={() => setViewerTab('3d')}
                    className={`segment-btn ${viewerTab === '3d' ? 'segment-btn-active' : 'segment-btn-inactive'}`}
                  >
                    3D
                  </button>
                  <button
                    onClick={() => setViewerTab('surface')}
                    className={`segment-btn ${viewerTab === 'surface' ? 'segment-btn-active' : 'segment-btn-inactive'}`}
                  >
                    Surface
                  </button>
                  <button
                    onClick={() => setViewerTab('pocket')}
                    className={`segment-btn ${viewerTab === 'pocket' ? 'segment-btn-active' : 'segment-btn-inactive'}`}
                  >
                    Binding Pocket
                  </button>
                </div>

                {/* 3Dmol Interactive Canvas */}
                <div className="w-full h-[380px] sm:h-[420px] lg:h-[450px] bg-slate-950 rounded-2xl relative shadow-inner overflow-hidden border border-slate-800">
                  {viewerTab === '2d' ? (
                    <div className="w-full h-full bg-white flex items-center justify-center p-4 sm:p-6 overflow-hidden">
                      {analysisResult.svg2d ? (
                        <div
                          className="w-full h-full flex items-center justify-center [&>svg]:max-h-[380px] [&>svg]:h-full [&>svg]:w-full [&>svg]:scale-130 [&>svg]:origin-center drop-shadow-xs transition-transform"
                          dangerouslySetInnerHTML={{ __html: analysisResult.svg2d }}
                        />
                      ) : (
                        <p className="text-xs text-gray-400">2D structure not available</p>
                      )}
                    </div>
                  ) : (
                    <MolViewer
                      ref={molViewerRef}
                      compoundName={compoundDisplayName}
                      sdfData={analysisResult.mblock || analysisResult.sdf || analysisResult.pubchem?.sdf}
                      styleType={viewerTab === 'surface' ? 'surface' : viewerTab === 'pocket' ? 'pocket' : viewerStyle}
                      height="100%"
                    />
                  )}

                  {/* Floating Canvas Controls Overlay / Toolbox */}
                  {viewerTab !== '2d' && (
                    <div className="absolute bottom-3 left-1/2 -translate-x-1/2 flex items-center gap-1.5 bg-slate-900/85 backdrop-blur-md px-3.5 py-1.5 rounded-full border border-white/15 text-white/85 shadow-xl">
                      <button
                        onClick={() => molViewerRef.current?.resetOrientation()}
                        className="p-1 rounded-full hover:text-emerald-400 hover:bg-white/10 transition-colors"
                        title="Reset Orientation"
                      >
                        <RotateCcw className="w-3.5 h-3.5" />
                      </button>
                      <button
                        onClick={() => {
                          const nextStyle = viewerStyle === 'stick' ? 'sphere' : viewerStyle === 'sphere' ? 'cartoon' : 'stick';
                          setViewerStyle(nextStyle);
                        }}
                        className="p-1 rounded-full hover:text-emerald-400 hover:bg-white/10 transition-colors"
                        title={`Toggle Representation (${viewerStyle})`}
                      >
                        <Atom className="w-3.5 h-3.5" />
                      </button>
                      <button
                        onClick={() => molViewerRef.current?.zoomIn()}
                        className="p-1 rounded-full hover:text-emerald-400 hover:bg-white/10 transition-colors"
                        title="Zoom In"
                      >
                        <ZoomIn className="w-3.5 h-3.5" />
                      </button>
                      <button
                        onClick={() => molViewerRef.current?.zoomOut()}
                        className="p-1 rounded-full hover:text-emerald-400 hover:bg-white/10 transition-colors"
                        title="Zoom Out"
                      >
                        <ZoomOut className="w-3.5 h-3.5" />
                      </button>
                      <button
                        onClick={() => {
                          const spinning = molViewerRef.current?.toggleSpin();
                          setIsSpinning(!!spinning);
                        }}
                        className={`p-1 rounded-full transition-colors ${isSpinning ? 'text-emerald-400 bg-white/15' : 'hover:text-emerald-400 hover:bg-white/10'}`}
                        title={isSpinning ? 'Pause Auto-Rotation' : 'Start Auto-Rotation'}
                      >
                        {isSpinning ? <Pause className="w-3.5 h-3.5" /> : <Play className="w-3.5 h-3.5" />}
                      </button>
                      <button
                        onClick={() => molViewerRef.current?.exportImage(`${compoundDisplayName}_3d.png`)}
                        className="p-1 rounded-full hover:text-emerald-400 hover:bg-white/10 transition-colors"
                        title="Capture PNG Snapshot"
                      >
                        <Camera className="w-3.5 h-3.5" />
                      </button>
                      <button
                        onClick={() => molViewerRef.current?.toggleFullscreen()}
                        className="p-1 rounded-full hover:text-emerald-400 hover:bg-white/10 transition-colors"
                        title="Toggle Fullscreen"
                      >
                        <Maximize2 className="w-3.5 h-3.5" />
                      </button>
                    </div>
                  )}
                </div>
              </div>
            </div>

            {/* ── RIGHT PANEL: Target Information & ADMET Snapshot (Col 3.5) ── */}
            <div className="lg:col-span-3 glass-panel p-5 flex flex-col justify-between space-y-4">
              <div>
                <div className="flex items-center justify-between pb-3 border-b border-gray-100/80">
                  <div className="flex items-center gap-2">
                    <Target className="w-4 h-4 text-emerald-600" />
                    <h3 className="text-sm font-bold text-gray-900">Target Information</h3>
                  </div>
                  <MoreVertical className="w-4 h-4 text-gray-400 cursor-pointer hover:text-gray-600" />
                </div>

                {/* Target Name + UniProt Badge */}
                <div className="flex items-start justify-between mt-3">
                  <div>
                    <h4 className="text-lg font-bold text-gray-900 leading-tight">
                      {activeTarget}
                    </h4>
                    <p className="text-xs text-gray-400 mt-0.5">
                      {activeTarget === 'COX2' || activeTarget === 'COX-2' ? 'Cyclooxygenase-2' : `${activeTarget} Receptor`}
                    </p>
                  </div>
                  <span className="px-2 py-0.5 bg-emerald-100 text-emerald-800 rounded-md text-[11px] font-mono font-bold">
                    P35354
                  </span>
                </div>

                {/* Target Metadata details */}
                <div className="space-y-1.5 mt-3 text-xs">
                  <div className="flex justify-between py-1 border-b border-gray-50">
                    <span className="text-gray-400">Protein Family</span>
                    <span className="font-medium text-gray-800">Oxidoreductase</span>
                  </div>
                  <div className="flex justify-between py-1 border-b border-gray-50">
                    <span className="text-gray-400">Organism</span>
                    <span className="font-medium text-gray-800">Homo sapiens</span>
                  </div>
                  <div className="flex justify-between py-1 border-b border-gray-50">
                    <span className="text-gray-400">UniProt ID</span>
                    <span className="font-mono text-gray-800 font-medium">P35354</span>
                  </div>
                  <div className="flex justify-between py-1 border-b border-gray-50">
                    <span className="text-gray-400">PDB ID</span>
                    <span className="font-mono text-gray-800 font-medium">5F19</span>
                  </div>
                  <div className="flex justify-between py-1">
                    <span className="text-gray-400">Sequence Length</span>
                    <span className="font-mono text-gray-800 font-medium">604 aa</span>
                  </div>
                </div>

                {/* Action buttons */}
                <div className="grid grid-cols-2 gap-2 mt-3">
                  <button
                    onClick={() => navigate('/binding-affinity')}
                    className="py-1.5 px-2 bg-emerald-50 hover:bg-emerald-100 border border-emerald-200 text-emerald-900 text-xs font-semibold rounded-xl transition-colors flex items-center justify-center gap-1.5"
                  >
                    <Target className="w-3.5 h-3.5 text-emerald-700" />
                    <span>Binding Affinity</span>
                  </button>
                  <button
                    onClick={() => navigate('/docking')}
                    className="py-1.5 px-2 bg-emerald-50 hover:bg-emerald-100 border border-emerald-200 text-emerald-900 text-xs font-semibold rounded-xl transition-colors flex items-center justify-center gap-1.5"
                  >
                    <Box className="w-3.5 h-3.5 text-emerald-700" />
                    <span>Molecular Docking</span>
                  </button>
                </div>
              </div>

              {/* ADMET Snapshot Row */}
              {statusInfo && (
                <div className="pt-3 border-t border-gray-100/80 space-y-2">
                  <div className="flex items-center justify-between text-xs">
                    <span className="font-semibold text-gray-900">ADMET Snapshot</span>
                    <button
                      onClick={() => navigate('/admet')}
                      className="text-[11px] text-emerald-700 hover:text-emerald-900 font-medium"
                    >
                      View All
                    </button>
                  </div>
                  <div className="grid grid-cols-3 gap-2">
                    <div className="bg-white/80 p-2 rounded-xl border border-gray-100 text-center">
                      <p className="text-[10px] text-gray-400 font-medium">Lipinski</p>
                      <p className="text-xs font-bold text-emerald-600 mt-0.5">
                        {statusInfo.lipinskiPass ? 'Pass' : 'Fail'}
                      </p>
                    </div>
                    <div className="bg-white/80 p-2 rounded-xl border border-gray-100 text-center">
                      <p className="text-[10px] text-gray-400 font-medium">Absorption</p>
                      <p className="text-xs font-bold text-emerald-600 mt-0.5">
                        {statusInfo.absorption}
                      </p>
                    </div>
                    <div className="bg-white/80 p-2 rounded-xl border border-gray-100 text-center">
                      <p className="text-[10px] text-gray-400 font-medium">Toxicity</p>
                      <p className="text-xs font-bold text-emerald-600 mt-0.5">
                        {statusInfo.toxicity}
                      </p>
                    </div>
                  </div>
                </div>
              )}
            </div>
          </section>

          {/* ── 3. Middle 4 Metric Cards with Wave Vectors ── */}
          <section className="grid grid-cols-2 lg:grid-cols-4 gap-4">
            {/* Metric 1 */}
            <div className="metric-tile flex flex-col justify-between">
              <div className="flex items-center justify-between">
                <p className="metric-label">Molecular Weight</p>
                <div className="p-1.5 rounded-lg bg-emerald-50 text-emerald-700">
                  <Atom className="w-4 h-4" />
                </div>
              </div>
              <div className="mt-2">
                <p className="metric-value">
                  {desc.mw ? Number(desc.mw).toFixed(2) : '180.16'}
                  <span className="metric-unit">g/mol</span>
                </p>
              </div>
              {/* Wave SVG */}
              <svg className="w-full h-6 mt-2 opacity-60 text-emerald-500" viewBox="0 0 100 20" preserveAspectRatio="none">
                <path d="M0,10 Q25,2 50,12 T100,8 L100,20 L0,20 Z" fill="currentColor" fillOpacity="0.15" />
                <path d="M0,10 Q25,2 50,12 T100,8" fill="none" stroke="currentColor" strokeWidth="2" />
              </svg>
            </div>

            {/* Metric 2 */}
            <div className="metric-tile flex flex-col justify-between">
              <div className="flex items-center justify-between">
                <p className="metric-label">Drug-likeness Score</p>
                <div className="p-1.5 rounded-lg bg-purple-50 text-purple-700">
                  <Sparkles className="w-4 h-4" />
                </div>
              </div>
              <div className="mt-2">
                <p className="metric-value">
                  {desc.qed ? Number(desc.qed).toFixed(2) : '0.76'}
                  <span className="text-xs font-normal text-emerald-600 ml-1.5">(Good)</span>
                </p>
              </div>
              {/* Wave SVG */}
              <svg className="w-full h-6 mt-2 opacity-60 text-purple-500" viewBox="0 0 100 20" preserveAspectRatio="none">
                <path d="M0,12 Q20,18 45,8 T100,14 L100,20 L0,20 Z" fill="currentColor" fillOpacity="0.15" />
                <path d="M0,12 Q20,18 45,8 T100,14" fill="none" stroke="currentColor" strokeWidth="2" />
              </svg>
            </div>

            {/* Metric 3 */}
            <div className="metric-tile flex flex-col justify-between">
              <div className="flex items-center justify-between">
                <p className="metric-label">ADMET Score</p>
                <div className="p-1.5 rounded-lg bg-cyan-50 text-cyan-700">
                  <Shield className="w-4 h-4" />
                </div>
              </div>
              <div className="mt-2">
                <p className="metric-value">
                  0.71
                  <span className="text-xs font-normal text-amber-600 ml-1.5">(Moderate)</span>
                </p>
              </div>
              {/* Wave SVG */}
              <svg className="w-full h-6 mt-2 opacity-60 text-cyan-500" viewBox="0 0 100 20" preserveAspectRatio="none">
                <path d="M0,8 Q30,16 60,6 T100,10 L100,20 L0,20 Z" fill="currentColor" fillOpacity="0.15" />
                <path d="M0,8 Q30,16 60,6 T100,10" fill="none" stroke="currentColor" strokeWidth="2" />
              </svg>
            </div>

            {/* Metric 4 */}
            <div className="metric-tile flex flex-col justify-between">
              <div className="flex items-center justify-between">
                <p className="metric-label">Interaction Score</p>
                <div className="p-1.5 rounded-lg bg-blue-50 text-blue-700">
                  <Zap className="w-4 h-4" />
                </div>
              </div>
              <div className="mt-2">
                <p className="metric-value">
                  0.82
                  <span className="text-xs font-normal text-emerald-600 ml-1.5">(High)</span>
                </p>
              </div>
              {/* Wave SVG */}
              <svg className="w-full h-6 mt-2 opacity-60 text-blue-500" viewBox="0 0 100 20" preserveAspectRatio="none">
                <path d="M0,14 Q35,4 70,12 T100,6 L100,20 L0,20 Z" fill="currentColor" fillOpacity="0.15" />
                <path d="M0,14 Q35,4 70,12 T100,6" fill="none" stroke="currentColor" strokeWidth="2" />
              </svg>
            </div>
          </section>

          {/* ── 4. Bottom 3-Column AI & Research Section ── */}
          <section className="grid grid-cols-1 lg:grid-cols-3 gap-4">

            {/* Card 1: AI Molecular Insight */}
            <div className="glass-panel p-5 flex flex-col justify-between space-y-4">
              <div className="space-y-3">
                <div className="flex items-center gap-2 pb-2 border-b border-gray-100/80">
                  <Sparkles className="w-4 h-4 text-emerald-600 stroke-[2]" />
                  <h3 className="text-sm font-bold text-gray-900">AI Molecular Insight</h3>
                </div>
                <p className="text-xs text-gray-700 leading-relaxed">
                  {compoundDisplayName} shows potential interaction with {activeTarget} through hydrogen bonding and hydrophobic interactions within the active site. The binding affinity is predicted to be moderate with good drug-likeness properties.
                </p>
              </div>

              {/* Interaction Tag Pills */}
              <div className="flex flex-wrap gap-1.5 pt-2">
                <span className="tag-pill bg-emerald-100 text-emerald-800 border border-emerald-200">
                  Hydrogen Bonding
                </span>
                <span className="tag-pill bg-blue-100 text-blue-800 border border-blue-200">
                  Hydrophobic Interaction
                </span>
                <span className="tag-pill bg-purple-100 text-purple-800 border border-purple-200">
                  π-π Stacking
                </span>
                <span className="tag-pill bg-amber-100 text-amber-800 border border-amber-200">
                  Salt Bridge
                </span>
              </div>
            </div>

            {/* Card 2: AI Discovery Copilot */}
            <div className="glass-panel p-5 flex flex-col justify-between space-y-3">
              <div className="space-y-3">
                <div className="flex items-center justify-between pb-2 border-b border-gray-100/80">
                  <div className="flex items-center gap-2">
                    <Zap className="w-4 h-4 text-emerald-600" />
                    <h3 className="text-sm font-bold text-gray-900">AI Discovery Copilot</h3>
                  </div>
                  <button
                    onClick={() => navigate('/copilot')}
                    className="px-2.5 py-1 bg-emerald-100/80 hover:bg-emerald-200/80 text-emerald-900 text-[11px] font-semibold rounded-lg transition-colors flex items-center gap-1"
                  >
                    <Sparkles className="w-3 h-3 text-emerald-700" />
                    <span>Ask AI</span>
                  </button>
                </div>

                {/* Prompt pill */}
                <div className="p-2.5 rounded-xl bg-white/90 border border-gray-200/80 text-xs font-medium text-gray-800 shadow-2xs">
                  Why does {compoundDisplayName.toLowerCase()} bind {activeTarget}?
                </div>

                {/* AI Answer Bubble */}
                <div className="p-3 rounded-xl bg-emerald-50/60 border border-emerald-200/60 text-xs text-gray-700 space-y-1 leading-relaxed">
                  <p>
                    <span className="text-emerald-700 font-bold mr-1">✦</span>
                    {compoundDisplayName} forms hydrogen bonds with ARG-513 and SER-530 residues. The aromatic ring engages in hydrophobic interactions with VAL-349 and LEU-352, stabilizing the ligand in the binding pocket.
                  </p>
                </div>
              </div>

              {/* Confidence progress */}
              <div className="pt-2 border-t border-gray-100/80 flex items-center justify-between text-xs">
                <span className="font-semibold text-gray-600 text-[11px]">Confidence: 87%</span>
                <div className="w-28 h-2 bg-gray-200 rounded-full overflow-hidden">
                  <div className="h-full bg-emerald-500 rounded-full w-[87%]" />
                </div>
              </div>
            </div>

            {/* Card 3: Generate Research Report */}
            <div className="glass-panel p-5 flex flex-col justify-between space-y-3">
              <div className="space-y-2">
                <div className="flex items-center gap-2 pb-2 border-b border-gray-100/80">
                  <FileText className="w-4 h-4 text-emerald-600 stroke-[2]" />
                  <h3 className="text-sm font-bold text-gray-900">Generate Research Report</h3>
                </div>
                <p className="text-xs text-gray-500 leading-relaxed">
                  Create comprehensive AI-powered research reports with detailed analysis and insights.
                </p>

                {/* Radio Options */}
                <div className="space-y-1.5 pt-1">
                  <label className="flex items-center gap-2.5 text-xs text-gray-700 cursor-pointer">
                    <input
                      type="radio"
                      name="reportType"
                      checked={selectedReportType === 'basic'}
                      onChange={() => setSelectedReportType('basic')}
                      className="accent-emerald-600 w-3.5 h-3.5"
                    />
                    <span>Basic Summary</span>
                  </label>
                  <label className="flex items-center gap-2.5 text-xs text-gray-700 font-medium cursor-pointer">
                    <input
                      type="radio"
                      name="reportType"
                      checked={selectedReportType === 'scientific'}
                      onChange={() => setSelectedReportType('scientific')}
                      className="accent-emerald-600 w-3.5 h-3.5"
                    />
                    <span>Scientific Report</span>
                  </label>
                  <label className="flex items-center gap-2.5 text-xs text-gray-700 cursor-pointer">
                    <input
                      type="radio"
                      name="reportType"
                      checked={selectedReportType === 'publication'}
                      onChange={() => setSelectedReportType('publication')}
                      className="accent-emerald-600 w-3.5 h-3.5"
                    />
                    <span>Publication Style Report</span>
                  </label>
                </div>
              </div>

              {/* Big Generate AI Report Button */}
              <button
                onClick={handleGenerateReportClick}
                className="w-full py-2.5 px-4 bg-gradient-to-r from-emerald-600 to-teal-600 hover:from-emerald-700 hover:to-teal-700 text-white text-xs font-semibold rounded-xl shadow-md hover:shadow-emerald-600/25 flex items-center justify-center gap-2 transition-all active:scale-[0.98]"
              >
                <Sparkles className="w-3.5 h-3.5" />
                <span>Generate AI Report</span>
              </button>
            </div>
          </section>
        </div>
      )}

      {/* Candidate Comparison & Prioritization Modal */}
      <CandidateComparisonModal
        isOpen={isComparisonOpen}
        onClose={() => setIsComparisonOpen(false)}
        targetSymbol={targetInput || 'EGFR'}
        initialCandidates={
          analysisResult
            ? [
                {
                  name: `${compoundDisplayName} (Active Analysis)`,
                  smiles: analysisResult.smiles,
                  analysis_results: analysisResult,
                },
              ]
            : undefined
        }
      />
    </div>
  );
};

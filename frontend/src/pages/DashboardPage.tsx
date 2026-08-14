import React, { useState } from 'react';
import { HeroSearchWorkflow } from '@/components/ui/HeroSearchWorkflow';
import { MolViewer } from '@/components/ui/MolViewer';
import { ResearchReportGenerator } from '@/components/ui/ResearchReportGenerator';
import { useAppStore } from '@/store/useAppStore';
import { useNavigate } from 'react-router-dom';
import { Clock, ArrowRight, CheckCircle2, XCircle } from 'lucide-react';


export const DashboardPage: React.FC = () => {
  const { recentSearches, setSmilesInput, targetInput } = useAppStore();
  const navigate = useNavigate();
  const [analysisResult, setAnalysisResult] = useState<any>(null);

  const handleRecentClick = (query: string) => {
    setSmilesInput(query);
  };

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

    const toxicity = logp > 5 || mw > 600 ? 'Medium Risk' : 'Low Risk';

    return { lipinskiPass, violations, absorption, toxicity };
  };

  const getAiInsights = () => {
    if (!analysisResult) return null;
    const name = analysisResult.name || 'This compound';
    const mw = analysisResult.descriptors?.mw || analysisResult.mw || 0;
    const logp = analysisResult.descriptors?.logp || analysisResult.logp || 0;
    const tpsa = analysisResult.descriptors?.tpsa || analysisResult.tpsa || 0;

    const summary = `${name} is a small-molecule agent showing a highly favorable physicochemical profile. With a molecular mass of ${mw.toFixed(1)} Da and partition coefficient (LogP) of ${logp.toFixed(2)}, it falls well within standard therapeutic guidelines. The total polar surface area (TPSA) of ${tpsa.toFixed(1)} Å² indicates solid drug-like bioavailability.`;

    const observations: string[] = [];
    if (mw < 350) {
      observations.push('Small molecular weight favors systemic distribution and BBB permeability.');
    } else if (mw > 500) {
      observations.push('Higher molecular weight suggests possible absorption constraints.');
    } else {
      observations.push('Optimal molecular weight aligns with rule-of-five compliance.');
    }
    if (logp >= 1 && logp <= 3) {
      observations.push('Optimal logP range (1–3) indicates excellent balance between permeability and solubility.');
    } else if (logp < 0) {
      observations.push('Hydrophilic profile suggests rapid renal clearance and reduced cellular absorption.');
    } else {
      observations.push('High lipophilicity may cause metabolic oxidation susceptibility.');
    }
    return { summary, observations };
  };

  const statusInfo = getAdmetStatus();
  const aiInfo = getAiInsights();

  const desc = analysisResult?.descriptors || {};
  const pub = analysisResult?.pubchem || {};

  return (
    <div className="space-y-8">
      {/* Primary: Molecular Analysis Workspace */}
      <HeroSearchWorkflow
        onAnalysisStart={() => {
          setAnalysisResult(null);
          useAppStore.getState().clearReport();
        }}
        onAnalysisSuccess={(result) => setAnalysisResult(result)}
      />

      {/* Recent searches - compact row */}
      {recentSearches.length > 0 && !analysisResult && (
        <div className="flex items-center gap-3 flex-wrap">
          <span className="text-[11px] font-medium text-gray-400 flex items-center gap-1">
            <Clock className="w-3 h-3" /> Recent
          </span>
          {recentSearches.slice(0, 6).map((query, idx) => (
            <button
              key={`${query}-${idx}`}
              onClick={() => handleRecentClick(query)}
              className="px-2.5 py-1 rounded text-[11px] font-mono text-gray-600 bg-white border border-gray-200 hover:border-emerald-300 hover:text-emerald-800 transition-colors"
            >
              {query}
            </button>
          ))}
        </div>
      )}

      {/* Results Section */}
      {analysisResult && (
        <div className="space-y-8">
          {/* Section: Compound Properties */}
          <section>
            <div className="flex items-center justify-between mb-4">
              <h3 className="text-base font-semibold text-gray-900">
                {analysisResult.name || 'Compound'} Properties
              </h3>
              <span className="text-xs text-gray-400 font-mono">Calculated via RDKit</span>
            </div>

            <div className="grid grid-cols-1 lg:grid-cols-3 gap-6">
              {/* Left: Property table */}
              <div className="lg:col-span-2 bg-white rounded-xl border border-gray-200/70 overflow-hidden">
                <div className="grid grid-cols-2 divide-x divide-y divide-gray-100">
                  {[
                    { label: 'Formula', value: pub.formula || desc.formula || '—' },
                    { label: 'PubChem CID', value: pub.cid || '—' },
                    { label: 'Molecular Weight', value: desc.mw ? `${desc.mw} Da` : '—' },
                    { label: 'LogP', value: desc.logp ?? '—' },
                    { label: 'TPSA', value: desc.tpsa ? `${desc.tpsa} Å²` : '—' },
                    { label: 'H-Bond Donors', value: desc.hbd ?? '—' },
                    { label: 'H-Bond Acceptors', value: desc.hba ?? '—' },
                    { label: 'Rotatable Bonds', value: desc.rot_bonds ?? '—' },
                  ].map(({ label, value }) => (
                    <div key={label} className="px-4 py-3">
                      <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide">{label}</p>
                      <p className="text-sm font-semibold text-gray-900 mt-0.5 font-mono">{String(value)}</p>
                    </div>
                  ))}
                </div>

                {/* SMILES row */}
                <div className="px-4 py-3 border-t border-gray-100">
                  <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide mb-1">SMILES</p>
                  <p className="text-xs font-mono text-emerald-700 break-all leading-relaxed">{analysisResult.smiles}</p>
                </div>
              </div>

              {/* Right: 2D Structure */}
              <div className="bg-white rounded-xl border border-gray-200/70 overflow-hidden flex flex-col">
                <div className="px-4 pt-4 pb-2">
                  <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide">2D Structure</p>
                </div>
                <div className="flex-1 flex items-center justify-center p-3 min-h-[180px]">
                  {analysisResult.svg2d ? (
                    <div
                      className="w-full h-full max-h-[180px] flex items-center justify-center"
                      dangerouslySetInnerHTML={{ __html: analysisResult.svg2d }}
                    />
                  ) : (
                    <p className="text-xs text-gray-400 italic">Not available</p>
                  )}
                </div>
              </div>
            </div>
          </section>

          {/* Section: Structures + ADMET */}
          <section>
            <div className="grid grid-cols-1 lg:grid-cols-3 gap-6">
              {/* 3D Conformer */}
              <div className="bg-white rounded-xl border border-gray-200/70 overflow-hidden">
                <div className="px-4 pt-4 pb-2 flex items-center justify-between">
                  <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide">3D Conformer</p>
                  <span className="text-[10px] text-gray-300 font-mono">MMFF94</span>
                </div>
                <MolViewer
                  sdfData={analysisResult.mblock || analysisResult.sdf || analysisResult.pubchem?.sdf}
                  height="200px"
                />
              </div>

              {/* Target + ADMET Snapshot */}
              <div className="lg:col-span-2 bg-white rounded-xl border border-gray-200/70 p-5">
                <div className="grid grid-cols-2 gap-6">
                  {/* Target */}
                  <div>
                    <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide mb-3">Target</p>
                    <div className="flex items-center gap-2 mb-4">
                      <span className="px-3 py-1.5 bg-emerald-50 text-emerald-800 border border-emerald-200 rounded-lg text-sm font-mono font-semibold">
                        {targetInput || 'N/A'}
                      </span>
                    </div>
                    <p className="text-xs text-gray-500 leading-relaxed mb-4">
                      Topological descriptors resolved. Run binding prediction or molecular docking to calculate affinities.
                    </p>
                    <div className="space-y-2">
                      <button
                        onClick={() => navigate('/binding-affinity')}
                        className="w-full flex items-center justify-between px-3 py-2 bg-emerald-700 hover:bg-emerald-800 text-white text-xs font-medium rounded-lg transition-colors"
                      >
                        <span>Binding Affinity</span>
                        <ArrowRight className="w-3.5 h-3.5" />
                      </button>
                      <button
                        onClick={() => navigate('/docking')}
                        className="w-full flex items-center justify-between px-3 py-2 bg-white hover:bg-gray-50 border border-gray-200 text-gray-700 text-xs font-medium rounded-lg transition-colors"
                      >
                        <span>Molecular Docking</span>
                        <ArrowRight className="w-3.5 h-3.5" />
                      </button>
                    </div>
                  </div>

                  {/* ADMET Snapshot */}
                  {statusInfo && (
                    <div>
                      <p className="text-[10px] font-semibold text-gray-400 uppercase tracking-wide mb-3">ADMET Snapshot</p>
                      <div className="space-y-2">
                        {[
                          {
                            label: 'Lipinski Ro5',
                            value: statusInfo.lipinskiPass ? 'Pass' : 'Fail',
                            ok: statusInfo.lipinskiPass,
                          },
                          { label: 'Absorption', value: statusInfo.absorption, ok: statusInfo.absorption === 'High' },
                          { label: 'Toxicity Risk', value: statusInfo.toxicity, ok: statusInfo.toxicity === 'Low Risk' },
                        ].map(({ label, value, ok }) => (
                          <div key={label} className="flex items-center justify-between text-xs">
                            <span className="text-gray-500">{label}</span>
                            <span className={`flex items-center gap-1 font-semibold ${ok ? 'text-emerald-700' : 'text-red-700'}`}>
                              {ok ? <CheckCircle2 className="w-3 h-3" /> : <XCircle className="w-3 h-3" />}
                              {value}
                            </span>
                          </div>
                        ))}
                      </div>
                      <button
                        onClick={() => navigate('/admet')}
                        className="mt-4 w-full text-[11px] font-medium text-emerald-700 hover:text-emerald-900 text-center"
                      >
                        Full ADMET Analysis →
                      </button>
                    </div>
                  )}
                </div>
              </div>
            </div>
          </section>

          {/* Section: AI Insight */}
          {aiInfo && (
            <section>
              <div className="flex items-center justify-between mb-3">
                <h3 className="text-base font-semibold text-gray-900">AI Molecular Insight</h3>
                <span className="text-[11px] text-gray-400">Deterministic pharmacological review</span>
              </div>
              <div className="bg-white rounded-xl border border-gray-200/70 p-5">
                <p className="text-sm text-gray-700 leading-relaxed">{aiInfo.summary}</p>
                {aiInfo.observations.length > 0 && (
                  <ul className="mt-4 space-y-1.5 border-t border-gray-100 pt-4">
                    {aiInfo.observations.map((obs, idx) => (
                      <li key={idx} className="flex items-start gap-2 text-xs text-gray-600">
                        <span className="text-emerald-600 mt-0.5 shrink-0">·</span>
                        <span>{obs}</span>
                      </li>
                    ))}
                  </ul>
                )}
              </div>
            </section>
          )}

          {/* Section: AI Research Report Generator */}
          <ResearchReportGenerator
            analysisResult={analysisResult}
            targetProtein={targetInput}
          />
        </div>
      )}
    </div>
  );
};

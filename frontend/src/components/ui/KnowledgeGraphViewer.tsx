import React, { useEffect, useRef, useState, useImperativeHandle, forwardRef } from 'react';
import cytoscape, { Core, EventObject } from 'cytoscape';
import {
  ZoomIn,
  ZoomOut,
  Maximize2,
  RotateCcw,
  Download,
  Sparkles,
  Layers,
} from 'lucide-react';

export interface GraphNode {
  id: string;
  label: string;
  type: string;
  degree?: number;
  properties?: Record<string, any>;
}

export interface GraphEdge {
  id?: string;
  source: string;
  target: string;
  label: string;
  weight?: number;
}

export interface KnowledgeGraphViewerHandle {
  fit: () => void;
  zoomIn: () => void;
  zoomOut: () => void;
  resetLayout: () => void;
  exportPng: () => void;
  focusNode: (nodeId: string) => void;
}

interface KnowledgeGraphViewerProps {
  elements?: {
    nodes?: Array<{ data: { id: string; label: string; type: string; [key: string]: any } }>;
    edges?: Array<{ data: { id?: string; source: string; target: string; label: string; [key: string]: any } }>;
  };
  rawNodes?: GraphNode[];
  rawEdges?: GraphEdge[];
  height?: string;
  layoutName?: 'cose' | 'concentric' | 'breadthfirst' | 'circle' | 'grid';
  activeFilters?: {
    Drug: boolean;
    Target: boolean;
    Disease: boolean;
    Pathway: boolean;
  };
  onSelectNode?: (nodeData: GraphNode | null) => void;
  onSelectEdge?: (edgeData: GraphEdge | null) => void;
}

const DEFAULT_NODES: GraphNode[] = [
  { id: 'DRUG:Aspirin', label: 'Aspirin', type: 'Drug', degree: 4 },
  { id: 'TARGET:COX2', label: 'COX-2 (PTGS2)', type: 'Target', degree: 3 },
  { id: 'TARGET:COX1', label: 'COX-1 (PTGS1)', type: 'Target', degree: 2 },
  { id: 'TARGET:IKBKB', label: 'IKK-beta (IKBKB)', type: 'Target', degree: 2 },
  { id: 'DISEASE:Colorectal Cancer', label: 'Colorectal Cancer', type: 'Disease', degree: 2 },
  { id: 'DISEASE:Inflammation', label: 'Chronic Inflammation', type: 'Disease', degree: 2 },
  { id: 'DISEASE:Thrombosis', label: 'Arterial Thrombosis', type: 'Disease', degree: 1 },
  { id: 'PATHWAY:Prostaglandin Synthesis', label: 'Prostaglandin Synthesis', type: 'Pathway', degree: 3 },
  { id: 'PATHWAY:NF-kB Signaling', label: 'NF-kB Signaling Pathway', type: 'Pathway', degree: 2 },
];

const DEFAULT_EDGES: GraphEdge[] = [
  { source: 'DRUG:Aspirin', target: 'TARGET:COX2', label: 'INHIBITS', weight: 0.95 },
  { source: 'DRUG:Aspirin', target: 'TARGET:COX1', label: 'INHIBITS', weight: 0.92 },
  { source: 'DRUG:Aspirin', target: 'TARGET:IKBKB', label: 'MODULATES', weight: 0.68 },
  { source: 'TARGET:COX2', target: 'DISEASE:Colorectal Cancer', label: 'ASSOCIATED_WITH', weight: 0.88 },
  { source: 'TARGET:COX2', target: 'DISEASE:Inflammation', label: 'DRIVES', weight: 0.94 },
  { source: 'TARGET:COX1', target: 'DISEASE:Thrombosis', label: 'REGULATES', weight: 0.85 },
  { source: 'TARGET:COX2', target: 'PATHWAY:Prostaglandin Synthesis', label: 'PART_OF', weight: 0.99 },
  { source: 'TARGET:COX1', target: 'PATHWAY:Prostaglandin Synthesis', label: 'PART_OF', weight: 0.96 },
  { source: 'TARGET:IKBKB', target: 'PATHWAY:NF-kB Signaling', label: 'MEDIATES', weight: 0.91 },
  { source: 'PATHWAY:NF-kB Signaling', target: 'DISEASE:Colorectal Cancer', label: 'UPREGULATES', weight: 0.79 },
];

export const KnowledgeGraphViewer = forwardRef<KnowledgeGraphViewerHandle, KnowledgeGraphViewerProps>(
  (
    {
      elements,
      rawNodes,
      rawEdges,
      height = '560px',
      layoutName = 'cose',
      activeFilters = { Drug: true, Target: true, Disease: true, Pathway: true },
      onSelectNode,
      onSelectEdge,
    },
    ref
  ) => {
    const containerRef = useRef<HTMLDivElement>(null);
    const cyRef = useRef<Core | null>(null);
    const [selectedNodeLabel, setSelectedNodeLabel] = useState<string | null>(null);

    // Expose control methods via ref
    useImperativeHandle(ref, () => ({
      fit: () => cyRef.current?.fit(undefined, 30),
      zoomIn: () => {
        if (cyRef.current) {
          cyRef.current.zoom({
            level: cyRef.current.zoom() * 1.25,
            renderedPosition: { x: cyRef.current.width() / 2, y: cyRef.current.height() / 2 },
          });
        }
      },
      zoomOut: () => {
        if (cyRef.current) {
          cyRef.current.zoom({
            level: cyRef.current.zoom() * 0.8,
            renderedPosition: { x: cyRef.current.width() / 2, y: cyRef.current.height() / 2 },
          });
        }
      },
      resetLayout: () => {
        if (cyRef.current) {
          const layout = cyRef.current.layout({
            name: layoutName,
            animate: true,
            animationDuration: 500,
          });
          layout.run();
        }
      },
      exportPng: () => {
        if (cyRef.current) {
          const pngData = cyRef.current.png({ full: true, bg: '#080d1a', scale: 2 });
          const a = document.createElement('a');
          a.href = pngData;
          a.download = `molevia_knowledge_subgraph_${Date.now()}.png`;
          a.click();
        }
      },
      focusNode: (nodeId: string) => {
        if (cyRef.current) {
          const ele = cyRef.current.getElementById(nodeId);
          if (ele.length > 0) {
            cyRef.current.animate({
              center: { eles: ele },
              zoom: 1.4,
              duration: 400,
            });
            ele.select();
          }
        }
      },
    }));

    useEffect(() => {
      if (!containerRef.current) return;

      // Construct graph elements
      let cytoscapeElements: any[] = [];

      if (elements?.nodes && elements.nodes.length > 0) {
        cytoscapeElements = [
          ...elements.nodes.map((n) => ({ data: n.data })),
          ...(elements.edges || []).map((e, idx) => ({
            data: { id: e.data.id || `e${idx}`, ...e.data },
          })),
        ];
      } else {
        const nodesToUse = rawNodes && rawNodes.length > 0 ? rawNodes : DEFAULT_NODES;
        const edgesToUse = rawEdges && rawEdges.length > 0 ? rawEdges : DEFAULT_EDGES;

        cytoscapeElements = [
          ...nodesToUse.map((n) => ({
            data: { id: n.id, label: n.label, type: n.type, degree: n.degree || 1 },
          })),
          ...edgesToUse.map((e, idx) => ({
            data: {
              id: e.id || `e${idx}`,
              source: e.source,
              target: e.target,
              label: e.label,
              weight: e.weight || 1.0,
            },
          })),
        ];
      }

      if (cyRef.current) {
        cyRef.current.destroy();
      }

      const cy = cytoscape({
        container: containerRef.current,
        elements: cytoscapeElements,
        boxSelectionEnabled: false,
        autounselectify: false,
        style: [
          // ── Core Node Style ──
          {
            selector: 'node',
            style: {
              label: 'data(label)',
              color: '#f8fafc',
              'font-size': '11px',
              'font-family': 'Inter, system-ui, sans-serif',
              'font-weight': 600,
              'text-valign': 'bottom',
              'text-margin-y': 6,
              'text-outline-color': '#090d16',
              'text-outline-width': 2.5,
              'text-outline-opacity': 0.9,
              width: (ele: any) => {
                const type = ele.data('type');
                if (type === 'Drug') return 36;
                if (type === 'Target') return 30;
                if (type === 'Disease') return 28;
                return 24;
              },
              height: (ele: any) => {
                const type = ele.data('type');
                if (type === 'Drug') return 36;
                if (type === 'Target') return 30;
                if (type === 'Disease') return 28;
                return 24;
              },
              'background-color': (ele: any) => {
                const type = ele.data('type');
                if (type === 'Drug') return '#0284c7'; // Cyan/Blue
                if (type === 'Target') return '#9333ea'; // Purple
                if (type === 'Disease') return '#e11d48'; // Rose/Red
                if (type === 'Pathway') return '#059669'; // Emerald
                return '#475569';
              },
              'border-width': 2.5,
              'border-color': (ele: any) => {
                const type = ele.data('type');
                if (type === 'Drug') return '#38bdf8';
                if (type === 'Target') return '#c084fc';
                if (type === 'Disease') return '#fb7185';
                if (type === 'Pathway') return '#34d399';
                return '#94a3b8';
              },
              'border-opacity': 0.9,
              'shadow-blur': 12,
              'shadow-color': (ele: any) => {
                const type = ele.data('type');
                if (type === 'Drug') return '#0284c7';
                if (type === 'Target') return '#9333ea';
                if (type === 'Disease') return '#e11d48';
                if (type === 'Pathway') return '#059669';
                return '#000000';
              },
              'shadow-opacity': 0.4,
              'transition-property': 'background-color, border-color, border-width, opacity, width, height',
              'transition-duration': 200,
            },
          },

          // ── Selected Node Style ──
          {
            selector: 'node:selected',
            style: {
              'border-color': '#fbbf24',
              'border-width': 4,
              'shadow-color': '#f59e0b',
              'shadow-blur': 20,
              'shadow-opacity': 0.8,
            },
          },

          // ── Core Edge Style ──
          {
            selector: 'edge',
            style: {
              width: (ele: any) => (ele.data('weight') ? Math.max(1.5, ele.data('weight') * 2.5) : 1.75),
              'line-color': '#334155',
              'target-arrow-color': '#475569',
              'target-arrow-shape': 'triangle',
              'arrow-scale': 0.85,
              'curve-style': 'bezier',
              label: 'data(label)',
              color: '#94a3b8',
              'font-size': '8.5px',
              'font-family': 'Inter, system-ui, sans-serif',
              'font-weight': 600,
              'text-rotation': 'autorotate',
              'text-background-color': '#090d16',
              'text-background-opacity': 0.85,
              'text-background-padding': '2px',
              'text-background-shape': 'roundrectangle',
              'text-border-opacity': 0,
              opacity: 0.85,
              'transition-property': 'line-color, target-arrow-color, width, opacity',
              'transition-duration': 200,
            },
          },

          // ── Selected Edge Style ──
          {
            selector: 'edge:selected',
            style: {
              'line-color': '#fbbf24',
              'target-arrow-color': '#fbbf24',
              width: 3,
              opacity: 1,
              color: '#fde68a',
            },
          },

          // ── Highlighted / Dimmed Classes ──
          {
            selector: '.dimmed',
            style: {
              opacity: 0.15,
            },
          },
          {
            selector: '.highlighted',
            style: {
              opacity: 1,
              'line-color': '#38bdf8',
              'target-arrow-color': '#38bdf8',
              width: 2.5,
            },
          },
        ] as any,
        layout: {
          name: layoutName,
          animate: true,
          animationDuration: 600,
          fit: true,
          padding: 40,
        },
      });

      // Node selection & highlight propagation
      cy.on('select', 'node', (e: EventObject) => {
        const node = e.target;
        const neighborhood = node.neighborhood().add(node);

        cy.elements().removeClass('highlighted').addClass('dimmed');
        neighborhood.removeClass('dimmed').addClass('highlighted');

        setSelectedNodeLabel(node.data('label'));
        if (onSelectNode) {
          onSelectNode({
            id: node.data('id'),
            label: node.data('label'),
            type: node.data('type'),
            degree: node.connectedEdges().length,
            properties: node.data(),
          });
        }
      });

      cy.on('unselect', 'node', () => {
        cy.elements().removeClass('dimmed highlighted');
        setSelectedNodeLabel(null);
        if (onSelectNode) onSelectNode(null);
      });

      cy.on('select', 'edge', (e: EventObject) => {
        const edge = e.target;
        if (onSelectEdge) {
          onSelectEdge({
            id: edge.data('id'),
            source: edge.data('source'),
            target: edge.data('target'),
            label: edge.data('label'),
            weight: edge.data('weight'),
          });
        }
      });

      cy.on('tap', (e: EventObject) => {
        if (e.target === cy) {
          cy.elements().removeClass('dimmed highlighted');
          setSelectedNodeLabel(null);
          if (onSelectNode) onSelectNode(null);
          if (onSelectEdge) onSelectEdge(null);
        }
      });

      cyRef.current = cy;

      return () => {
        cy.destroy();
        cyRef.current = null;
      };
    }, [elements, rawNodes, rawEdges, layoutName]);

    // Apply active filters without destroying cy instance
    useEffect(() => {
      if (!cyRef.current) return;
      const cy = cyRef.current;

      cy.batch(() => {
        cy.nodes().forEach((node) => {
          const type = node.data('type') as keyof typeof activeFilters;
          const isVisible = activeFilters[type] !== false;
          (node as any).style('display', isVisible ? 'element' : 'none');
        });
      });
    }, [activeFilters]);

    return (
      <div className="relative w-full rounded-2xl border border-slate-800 bg-[#080d1a] overflow-hidden shadow-2xl">
        {/* Ambient background mesh glow */}
        <div className="absolute inset-0 bg-[radial-gradient(#1e293b_1px,transparent_1px)] [background-size:20px_20px] opacity-25 pointer-events-none" />
        <div className="absolute -top-24 -left-24 w-72 h-72 bg-emerald-500/10 rounded-full blur-3xl pointer-events-none" />
        <div className="absolute -bottom-24 -right-24 w-72 h-72 bg-blue-500/10 rounded-full blur-3xl pointer-events-none" />

        {/* Floating Top HUD */}
        <div className="absolute top-3.5 left-4 z-10 flex items-center gap-2 pointer-events-none">
          <div className="px-3 py-1.5 rounded-xl bg-slate-900/90 backdrop-blur-md border border-slate-700/80 shadow-lg text-[11px] text-slate-300 font-medium flex items-center gap-2">
            <span className="w-2 h-2 rounded-full bg-emerald-500 animate-pulse" />
            <span>Interactive Multi-Hop Subgraph</span>
            {selectedNodeLabel && (
              <span className="font-bold text-amber-400 pl-1 border-l border-slate-700">
                Selected: {selectedNodeLabel}
              </span>
            )}
          </div>
        </div>

        {/* Floating Viewport Toolbar */}
        <div className="absolute top-3.5 right-4 z-10 flex items-center gap-1.5 bg-slate-900/90 backdrop-blur-md border border-slate-700/80 rounded-xl p-1 shadow-lg">
          <button
            onClick={() => {
              if (cyRef.current) {
                cyRef.current.zoom({
                  level: cyRef.current.zoom() * 1.25,
                  renderedPosition: { x: cyRef.current.width() / 2, y: cyRef.current.height() / 2 },
                });
              }
            }}
            title="Zoom In"
            className="w-7 h-7 rounded-lg text-slate-400 hover:text-white hover:bg-slate-800 flex items-center justify-center transition-colors"
          >
            <ZoomIn className="w-3.5 h-3.5" />
          </button>
          <button
            onClick={() => {
              if (cyRef.current) {
                cyRef.current.zoom({
                  level: cyRef.current.zoom() * 0.8,
                  renderedPosition: { x: cyRef.current.width() / 2, y: cyRef.current.height() / 2 },
                });
              }
            }}
            title="Zoom Out"
            className="w-7 h-7 rounded-lg text-slate-400 hover:text-white hover:bg-slate-800 flex items-center justify-center transition-colors"
          >
            <ZoomOut className="w-3.5 h-3.5" />
          </button>
          <button
            onClick={() => cyRef.current?.fit(undefined, 30)}
            title="Fit to Viewport"
            className="w-7 h-7 rounded-lg text-slate-400 hover:text-white hover:bg-slate-800 flex items-center justify-center transition-colors"
          >
            <Maximize2 className="w-3.5 h-3.5" />
          </button>
          <button
            onClick={() => {
              if (cyRef.current) {
                cyRef.current.layout({ name: layoutName, animate: true, animationDuration: 500 }).run();
              }
            }}
            title="Re-run Layout Physics"
            className="w-7 h-7 rounded-lg text-slate-400 hover:text-white hover:bg-slate-800 flex items-center justify-center transition-colors"
          >
            <RotateCcw className="w-3.5 h-3.5" />
          </button>
          <div className="w-px h-4 bg-slate-700 mx-0.5" />
          <button
            onClick={() => {
              if (cyRef.current) {
                const pngData = cyRef.current.png({ full: true, bg: '#080d1a', scale: 2 });
                const a = document.createElement('a');
                a.href = pngData;
                a.download = `molevia_knowledge_subgraph_${Date.now()}.png`;
                a.click();
              }
            }}
            title="Export High-Res PNG"
            className="w-7 h-7 rounded-lg text-emerald-400 hover:text-emerald-300 hover:bg-slate-800 flex items-center justify-center transition-colors"
          >
            <Download className="w-3.5 h-3.5" />
          </button>
        </div>

        {/* Cytoscape Canvas Container */}
        <div ref={containerRef} style={{ height }} className="w-full relative z-0 cursor-grab active:cursor-grabbing" />
      </div>
    );
  }
);

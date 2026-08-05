import React, { useEffect, useRef } from 'react';
import cytoscape from 'cytoscape';

interface KnowledgeGraphViewerProps {
  nodes?: Array<{ id: string; label: string; type: string }>;
  edges?: Array<{ source: string; target: string; label: string }>;
  height?: string;
}

export const KnowledgeGraphViewer: React.FC<KnowledgeGraphViewerProps> = ({
  nodes = [],
  edges = [],
  height = '420px',
}) => {
  const containerRef = useRef<HTMLDivElement>(null);

  useEffect(() => {
    if (!containerRef.current) return;

    // Default graph elements if none provided
    const defaultNodes = nodes.length > 0 ? nodes : [
      { id: 'DRUG:Aspirin', label: 'Aspirin', type: 'Drug' },
      { id: 'TARGET:COX2', label: 'COX2', type: 'Target' },
      { id: 'TARGET:COX1', label: 'COX1', type: 'Target' },
      { id: 'DISEASE:Colorectal Cancer', label: 'Colorectal Cancer', type: 'Disease' },
      { id: 'PATHWAY:Prostaglandin Synthesis', label: 'Prostaglandin Synthesis', type: 'Pathway' },
    ];

    const defaultEdges = edges.length > 0 ? edges : [
      { source: 'DRUG:Aspirin', target: 'TARGET:COX2', label: 'INHIBITS' },
      { source: 'DRUG:Aspirin', target: 'TARGET:COX1', label: 'INHIBITS' },
      { source: 'TARGET:COX2', target: 'DISEASE:Colorectal Cancer', label: 'ASSOCIATED' },
      { source: 'TARGET:COX2', target: 'PATHWAY:Prostaglandin Synthesis', label: 'PART_OF' },
    ];

    const elements = [
      ...defaultNodes.map((n) => ({
        data: { id: n.id, label: n.label, type: n.type },
      })),
      ...defaultEdges.map((e, idx) => ({
        data: { id: `e${idx}`, source: e.source, target: e.target, label: e.label },
      })),
    ];

    const cy = cytoscape({
      container: containerRef.current,
      elements,
      style: [
        {
          selector: 'node',
          style: {
            label: 'data(label)',
            color: '#f3f4f6',
            'font-size': '10px',
            'text-valign': 'bottom',
            'text-margin-y': 4,
            'background-color': (ele: any) => {
              const type = ele.data('type');
              if (type === 'Drug') return '#3b82f6';
              if (type === 'Target') return '#8b5cf6';
              if (type === 'Disease') return '#ef4444';
              if (type === 'Pathway') return '#10b981';
              return '#6b7280';
            },
            width: 24,
            height: 24,
          },
        },
        {
          selector: 'edge',
          style: {
            width: 1.5,
            'line-color': '#374151',
            'target-arrow-color': '#374151',
            'target-arrow-shape': 'triangle',
            'curve-style': 'bezier',
            label: 'data(label)',
            color: '#9ca3af',
            'font-size': '8px',
          },
        },
      ],
      layout: {
        name: 'cose',
        animate: true,
      },
    });

    return () => {
      cy.destroy();
    };
  }, [nodes, edges]);

  return (
    <div
      ref={containerRef}
      style={{ height }}
      className="w-full rounded-xl border border-slate-800 bg-[#090d16] relative overflow-hidden"
    />
  );
};

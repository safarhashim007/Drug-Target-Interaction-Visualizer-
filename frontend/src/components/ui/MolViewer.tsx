import React, { useEffect, useRef } from 'react';

interface MolViewerProps {
  pdbData?: string;
  sdfData?: string;
  height?: string;
  styleType?: 'stick' | 'sphere' | 'cartoon';
}

export const MolViewer: React.FC<MolViewerProps> = ({
  pdbData,
  sdfData,
  height = '320px',
  styleType = 'stick',
}) => {
  const containerRef = useRef<HTMLDivElement>(null);

  useEffect(() => {
    if (!containerRef.current) return;
    
    // Import 3Dmol dynamically or access global $3Dmol if window available
    const initViewer = async () => {
      try {
        const $3Dmol = (await import('3dmol')).default || (window as any).$3Dmol;
        if (!$3Dmol) return;

        const viewer = $3Dmol.createViewer(containerRef.current, {
          backgroundColor: '#090d16',
        });

        if (pdbData) {
          viewer.addModel(pdbData, 'pdb');
        } else if (sdfData) {
          viewer.addModel(sdfData, 'sdf');
        } else {
          // Fallback sample structure (Aspirin conformer)
          const defaultSdf = `
  Mrv1824 08052600003D 0   0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.8000    1.0392    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2000    2.0785    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    2.0785    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.6000    1.0392    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  M  END
`;
          viewer.addModel(defaultSdf, 'sdf');
        }

        if (styleType === 'cartoon') {
          viewer.setStyle({}, { cartoon: { color: 'spectrum' } });
        } else if (styleType === 'sphere') {
          viewer.setStyle({}, { sphere: { colorscheme: 'Jmol' } });
        } else {
          viewer.setStyle({}, { stick: { colorscheme: 'Jmol', radius: 0.25 } });
        }

        viewer.zoomTo();
        viewer.render();
      } catch (err) {
        console.warn('3Dmol viewer initialization fallback:', err);
      }
    };

    initViewer();
  }, [pdbData, sdfData, styleType]);

  return (
    <div
      ref={containerRef}
      style={{ height, width: '100%' }}
      className="relative rounded-xl border border-slate-800 overflow-hidden bg-[#090d16]"
    />
  );
};

import React, { useEffect, useRef } from 'react';

interface MolViewerProps {
  pdbData?: string;
  sdfData?: string;
  height?: string;
  styleType?: 'stick' | 'sphere' | 'cartoon';
}

const load3Dmol = async (): Promise<any> => {
  if (typeof window !== 'undefined') {
    if ((window as any).$3Dmol?.createViewer) return (window as any).$3Dmol;
    if ((window as any)['3Dmol']?.createViewer) return (window as any)['3Dmol'];
  }
  try {
    const mod: any = await import('3dmol');
    if (mod?.createViewer) return mod;
    if (mod?.default?.createViewer) return mod.default;
    if (mod?.['3Dmol']?.createViewer) return mod['3Dmol'];
    if (typeof window !== 'undefined' && (window as any).$3Dmol?.createViewer) {
      return (window as any).$3Dmol;
    }
    return mod?.default || mod;
  } catch (e) {
    console.error('Failed to load 3Dmol library:', e);
    return typeof window !== 'undefined' ? (window as any).$3Dmol || (window as any)['3Dmol'] : null;
  }
};

export const MolViewer: React.FC<MolViewerProps> = ({
  pdbData,
  sdfData,
  height = '320px',
  styleType = 'stick',
}) => {
  const containerRef = useRef<HTMLDivElement>(null);

  useEffect(() => {
    let isMounted = true;

    const init = async () => {
      if (!containerRef.current) return;
      const $3Dmol = await load3Dmol();
      if (!$3Dmol || !containerRef.current || !isMounted) return;

      containerRef.current.innerHTML = '';

      const viewer = $3Dmol.createViewer(containerRef.current, {
        backgroundColor: '#0f172a',
      });

      if (!viewer) return;

      let hasModel = false;

      // 1. Add Receptor Structure if present
      if (pdbData && pdbData.trim()) {
        try {
          const recModel = viewer.addModel(pdbData, 'pdb');
          if (recModel) {
            hasModel = true;
            if (styleType === 'cartoon') {
              recModel.setStyle({}, { cartoon: { color: 'spectrum', opacity: 0.9 } });
            } else if (styleType === 'sphere') {
              recModel.setStyle({}, { sphere: { colorscheme: 'Jmol', scale: 0.25 } });
            } else {
              recModel.setStyle({}, { stick: { colorscheme: 'Jmol', radius: 0.15, opacity: 0.85 } });
            }
          }
        } catch (err) {
          console.warn('PDB structure parsing warning:', err);
        }
      }

      // 2. Add Ligand Structure if present
      if (sdfData && sdfData.trim()) {
        try {
          const ligModel = viewer.addModel(sdfData, 'sdf');
          if (ligModel) {
            hasModel = true;
            if (pdbData && pdbData.trim()) {
              // Highlight ligand in active site with vibrant green sticks
              ligModel.setStyle({}, { stick: { colorscheme: 'greenCarbon', radius: 0.35 } });
            } else {
              if (styleType === 'sphere') {
                ligModel.setStyle({}, { sphere: { colorscheme: 'Jmol', scale: 0.35 } });
              } else if (styleType === 'cartoon') {
                ligModel.setStyle({}, { stick: { colorscheme: 'greenCarbon', radius: 0.25 } });
              } else {
                ligModel.setStyle({}, { stick: { colorscheme: 'Jmol', radius: 0.25 } });
              }
            }
          }
        } catch (err) {
          console.warn('SDF conformer parsing warning:', err);
        }
      }

      // 3. Fallback structure if neither was provided
      if (!hasModel) {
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
        const defModel = viewer.addModel(defaultSdf, 'sdf');
        if (defModel) {
          defModel.setStyle({}, { stick: { colorscheme: 'Jmol', radius: 0.25 } });
        }
      }

      viewer.zoomTo();
      viewer.render();

      // Trigger post-layout resize so canvas matches container exact dimensions
      setTimeout(() => {
        if (isMounted && viewer) {
          viewer.resize();
          viewer.render();
        }
      }, 50);
    };

    init();

    return () => {
      isMounted = false;
    };
  }, [pdbData, sdfData, styleType]);

  return (
    <div
      ref={containerRef}
      style={{ height, width: '100%', minHeight: height }}
      className="relative rounded-xl border border-gray-200 overflow-hidden bg-slate-900 shadow-inner"
    />
  );
};

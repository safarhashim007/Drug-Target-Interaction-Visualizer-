import React, { useEffect, useRef, useState, useImperativeHandle, forwardRef } from 'react';

export interface MolViewerHandle {
  zoomIn: () => void;
  zoomOut: () => void;
  resetOrientation: () => void;
  toggleSpin: () => boolean;
  exportImage: (filename?: string) => void;
  toggleFullscreen: () => void;
}

interface MolViewerProps {
  pdbData?: string;
  sdfData?: string;
  height?: string;
  styleType?: 'stick' | 'sphere' | 'cartoon' | 'surface' | 'pocket';
  backgroundColor?: string;
  compoundName?: string;
  showControls?: boolean;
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

export const MolViewer = forwardRef<MolViewerHandle, MolViewerProps>(({
  pdbData,
  sdfData,
  height = '320px',
  styleType = 'stick',
  backgroundColor = '#0f172a',
  compoundName = 'structure',
}, ref) => {
  const containerRef = useRef<HTMLDivElement>(null);
  const viewerRef = useRef<any>(null);
  const isSpinningRef = useRef<boolean>(false);

  // Imperative handle for parent components
  useImperativeHandle(ref, () => ({
    zoomIn: () => {
      if (viewerRef.current) {
        viewerRef.current.zoom(1.25, 200);
        viewerRef.current.render();
      }
    },
    zoomOut: () => {
      if (viewerRef.current) {
        viewerRef.current.zoom(0.8, 200);
        viewerRef.current.render();
      }
    },
    resetOrientation: () => {
      if (viewerRef.current) {
        viewerRef.current.zoomTo();
        viewerRef.current.render();
      }
    },
    toggleSpin: () => {
      if (viewerRef.current) {
        if (isSpinningRef.current) {
          viewerRef.current.spin(false);
          isSpinningRef.current = false;
        } else {
          viewerRef.current.spin('y', 1);
          isSpinningRef.current = true;
        }
        return isSpinningRef.current;
      }
      return false;
    },
    exportImage: (filename = `${compoundName.toLowerCase().replace(/[^a-z0-9]/g, '_')}_3d.png`) => {
      if (viewerRef.current && containerRef.current) {
        try {
          const uri = viewerRef.current.pngURI();
          if (uri) {
            const link = document.createElement('a');
            link.href = uri;
            link.download = filename;
            link.click();
          }
        } catch (e) {
          console.warn('Canvas export failed:', e);
        }
      }
    },
    toggleFullscreen: () => {
      if (!containerRef.current) return;
      if (!document.fullscreenElement) {
        containerRef.current.requestFullscreen?.().catch((err) => {
          console.warn('Fullscreen request error:', err);
        });
      } else {
        document.exitFullscreen?.().catch((err) => {
          console.warn('Exit fullscreen error:', err);
        });
      }
    },
  }));

  useEffect(() => {
    let isMounted = true;

    const init = async () => {
      if (!containerRef.current) return;
      const $3Dmol = await load3Dmol();
      if (!$3Dmol || !containerRef.current || !isMounted) return;

      containerRef.current.innerHTML = '';

      const viewer = $3Dmol.createViewer(containerRef.current, {
        backgroundColor,
      });

      if (!viewer) return;
      viewerRef.current = viewer;
      isSpinningRef.current = false;

      let hasModel = false;

      // 1. Add Receptor Structure if present
      if (pdbData && pdbData.trim()) {
        try {
          const recModel = viewer.addModel(pdbData, 'pdb');
          if (recModel) {
            hasModel = true;
            if (styleType === 'cartoon' || styleType === 'pocket') {
              recModel.setStyle({}, { cartoon: { color: 'spectrum', opacity: 0.9 } });
            } else if (styleType === 'sphere') {
              recModel.setStyle({}, { sphere: { colorscheme: 'Jmol', scale: 0.25 } });
            } else if (styleType === 'surface') {
              recModel.setStyle({}, { stick: { colorscheme: 'Jmol', radius: 0.15, opacity: 0.4 } });
              try {
                if ($3Dmol.SurfaceType) {
                  viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: 0.75, colorscheme: 'Jmol' }, { model: recModel });
                }
              } catch (surfErr) {
                console.warn('Surface rendering note:', surfErr);
              }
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
              if (styleType === 'pocket') {
                try {
                  if ($3Dmol.SurfaceType) {
                    viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: 0.5, color: '#10b981' }, { model: ligModel });
                  }
                } catch (e) {}
              }
            } else {
              if (styleType === 'sphere') {
                ligModel.setStyle({}, { sphere: { colorscheme: 'Jmol', scale: 0.35 } });
              } else if (styleType === 'surface') {
                ligModel.setStyle({}, { stick: { colorscheme: 'Jmol', radius: 0.2 } });
                try {
                  if ($3Dmol.SurfaceType) {
                    viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: 0.8, colorscheme: 'Jmol' }, { model: ligModel });
                  }
                } catch (surfErr) {
                  ligModel.setStyle({}, { sphere: { colorscheme: 'Jmol', scale: 0.4 } });
                }
              } else if (styleType === 'pocket') {
                ligModel.setStyle({}, { stick: { colorscheme: 'greenCarbon', radius: 0.32 } });
                try {
                  if ($3Dmol.SurfaceType) {
                    viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: 0.55, color: '#059669' }, { model: ligModel });
                  }
                } catch (e) {}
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
          if (styleType === 'sphere') {
            defModel.setStyle({}, { sphere: { colorscheme: 'Jmol', scale: 0.35 } });
          } else {
            defModel.setStyle({}, { stick: { colorscheme: 'Jmol', radius: 0.25 } });
          }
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
      }, 60);
    };

    init();

    const handleResize = () => {
      if (viewerRef.current) {
        viewerRef.current.resize();
        viewerRef.current.render();
      }
    };
    window.addEventListener('resize', handleResize);

    return () => {
      isMounted = false;
      window.removeEventListener('resize', handleResize);
    };
  }, [pdbData, sdfData, styleType, backgroundColor]);

  return (
    <div
      ref={containerRef}
      style={{ height, width: '100%', minHeight: height }}
      className="relative rounded-xl border border-gray-200 overflow-hidden bg-slate-900 shadow-inner group"
    />
  );
});

MolViewer.displayName = 'MolViewer';

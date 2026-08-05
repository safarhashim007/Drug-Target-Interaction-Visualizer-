"""
First-Class Trajectory Domain Model and Decoupled Trajectory Analyzer.

Defines TrajectoryFrame and Trajectory data models along with a storage-independent
TrajectoryAnalyzer for RMSD, RMSF per residue, Radius of Gyration (Rg), hydrogen bond
persistence, COM distance, ligand mobility, and secondary structure stability.
"""

from dataclasses import dataclass, field
from typing import Any, Dict, List


@dataclass
class TrajectoryFrame:
    """Individual frame capture within a simulation trajectory."""

    time_ps: float
    rmsd: float
    rmsf: List[float] = field(default_factory=list)
    radius_of_gyration: float = 0.0
    hbond_count: int = 0
    com_distance: float = 0.0
    protein_flexibility: float = 0.0
    ligand_mobility: float = 0.0


@dataclass
class Trajectory:
    """First-class trajectory domain model encapsulating frames and metadata."""

    frames: List[TrajectoryFrame] = field(default_factory=list)
    timestep_ps: float = 10.0
    total_time_ns: float = 10.0
    atom_count: int = 4500
    residue_count: int = 280
    metadata: Dict[str, Any] = field(default_factory=dict)


class TrajectoryAnalyzer:
    """Decoupled trajectory metrics analyzer."""

    def analyze(self, trajectory: Trajectory) -> Dict[str, Any]:
        """
        Compute summary metrics over all frames in the trajectory.

        Args:
            trajectory: Trajectory domain instance.

        Returns:
            Dict containing mean_rmsd, max_rmsd, mean_rmsf, mean_rg, hbond_persistence,
            mean_com_dist, ligand_mobility_index, and secondary_structure_stability.
        """
        if not trajectory.frames:
            return {
                "mean_rmsd": 0.0,
                "max_rmsd": 0.0,
                "mean_rmsf": [],
                "mean_rg": 0.0,
                "hbond_persistence": 0.0,
                "mean_com_dist": 0.0,
                "ligand_mobility_index": 0.0,
                "secondary_structure_stability": 0.0,
            }

        n_frames = len(trajectory.frames)
        rmsd_vals = [f.rmsd for f in trajectory.frames]
        rg_vals = [f.radius_of_gyration for f in trajectory.frames]
        hbond_vals = [f.hbond_count for f in trajectory.frames]
        com_vals = [f.com_distance for f in trajectory.frames]
        mobility_vals = [f.ligand_mobility for f in trajectory.frames]

        mean_rmsd = round(sum(rmsd_vals) / n_frames, 4)
        max_rmsd = round(max(rmsd_vals), 4)
        mean_rg = round(sum(rg_vals) / n_frames, 4)
        mean_com_dist = round(sum(com_vals) / n_frames, 4)
        ligand_mobility_index = round(sum(mobility_vals) / n_frames, 4)

        # Average RMSF across residues
        first_frame_rmsf = trajectory.frames[0].rmsf
        n_residues = len(first_frame_rmsf) if first_frame_rmsf else 0
        mean_rmsf: List[float] = []

        if n_residues > 0:
            for r_idx in range(n_residues):
                res_sum = sum(f.rmsf[r_idx] for f in trajectory.frames if len(f.rmsf) > r_idx)
                mean_rmsf.append(round(res_sum / n_frames, 4))

        # Hydrogen bond persistence: ratio of frames maintaining at least 1 H-bond
        hbond_active_frames = sum(1 for hb in hbond_vals if hb > 0)
        hbond_persistence = round(hbond_active_frames / float(n_frames), 4)

        # Secondary structure stability: inverse function of RMSD fluctuation
        ss_stability = round(max(0.0, min(1.0, 1.0 - (mean_rmsd / 5.0))), 4)

        return {
            "mean_rmsd": mean_rmsd,
            "max_rmsd": max_rmsd,
            "mean_rmsf": mean_rmsf[:50],  # Top 50 residues for compact payload
            "mean_rg": mean_rg,
            "hbond_persistence": hbond_persistence,
            "mean_com_dist": mean_com_dist,
            "ligand_mobility_index": ligand_mobility_index,
            "secondary_structure_stability": ss_stability,
            "total_frames": n_frames,
            "time_series": {
                "times_ps": [round(f.time_ps, 1) for f in trajectory.frames],
                "rmsd_a": rmsd_vals,
                "radius_of_gyration_a": rg_vals,
                "hbond_counts": hbond_vals,
                "com_distance_a": com_vals,
            },
        }

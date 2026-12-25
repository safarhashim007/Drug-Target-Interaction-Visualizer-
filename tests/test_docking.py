"""
Tests for Version 3.4 — Molecular Docking & 3D Structural Biology.

Covers:
- 3D PDB structure retrieval and PDB/mmCIF parsing
- 3D ETKDGv3 ligand conformer generation & MMFF94 force-field optimization
- Receptor preparation (water stripping, PDBQT formatting, grid box calculation)
- Docking engine abstraction (AutoDock Vina & GNINA engines)
- 3D pose interaction analysis (H-bonds, hydrophobic contacts, pi-stacking)
- 3Dmol.js viewer data generation & scientific summary
- Caching behavior (dock:{smiles}:{target}) and API endpoint POST /api/v1/dock-molecule
"""

from typing import Any
from unittest.mock import Mock

import pytest

from rdkit import Chem  # type: ignore

from ai.docking import (
    AutoDockVinaEngine,
    PlaceholderGninaEngine,
    dock_molecule,
    generate_docking_summary,
)
from ai.ligand_preparation import prepare_ligand_3d
from ai.pose_analysis import analyze_pose
from ai.protein_preparation import prepare_receptor
from ai.protein_structure import download_structure, parse_pdb
from schemas.docking import DockingResponse


@pytest.fixture(autouse=True)
def offline_rcsb(monkeypatch):
    """A minimal synthetic PDB payload exercises retrieval without external HTTP."""
    from ai import protein_structure

    response = Mock(status_code=200)
    response.text = (
        "HEADER    TEST PROTEIN                            25-JUL-26   1M17\n"
        "ATOM      1  N   MET A   1      24.000  12.000  45.000  1.00 20.00           N\n"
        "ATOM      2  CA  MET A   1      25.000  13.000  46.000  1.00 20.00           C\n"
        "END\n"
    )
    monkeypatch.setattr(protein_structure, "requests", Mock(get=Mock(return_value=response)))


class TestProteinStructureRetrieval:
    """Tests for 3D PDB structure download and parsing."""

    def test_parse_pdb_atoms_and_center(self) -> None:
        """parse_pdb extracts chains, residue count, waters, and grid center."""
        sample_pdb = (
            "HEADER    TEST PROTEIN                            25-JUL-26   1M17\n"
            "ATOM      1  N   MET A   1      24.000  12.000  45.000  1.00 20.00           N\n"
            "ATOM      2  CA  MET A   1      25.000  13.000  46.000  1.00 20.00           C\n"
            "HETATM    3  O   HOH A   2      20.000  10.000  40.000  1.00 20.00           O\n"
            "END"
        )
        meta = parse_pdb(sample_pdb)
        assert meta["chains"] == ["A"]
        assert meta["waters_count"] == 1
        assert meta["center"] == [22.5, 11.5, 43.0]

    def test_download_structure_egfr(self) -> None:
        """download_structure retrieves PDB text and metadata."""
        pdb_text, meta = download_structure("EGFR")
        assert "ATOM" in pdb_text
        assert meta["symbol"] == "EGFR"
        assert "center" in meta


class TestLigandPreparation3D:
    """Tests for 3D ETKDGv3 conformer embedding and MMFF94 force-field optimization."""

    def test_prepare_ligand_3d_aspirin(self) -> None:
        """prepare_ligand_3d generates 3D conformer, SDF block, and PDBQT text."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        res = prepare_ligand_3d(mol)
        assert res["mol_3d"] is not None
        assert "M  END" in res["sdf_block"]
        assert "ROOT" in res["pdbqt_text"]
        assert isinstance(res["conformer_energy"], float)
        assert res["optimization_method"] in ("MMFF94", "UFF", "ETKDGv3")


class TestProteinPreparation:
    """Tests for receptor cleaning, water stripping, and PDBQT generation."""

    def test_prepare_receptor(self) -> None:
        """prepare_receptor strips water molecules and generates grid box."""
        sample_pdb = (
            "ATOM      1  N   MET A   1      24.000  12.000  45.000  1.00 20.00           N\n"
            "HETATM    2  O   HOH A   2      20.000  10.000  40.000  1.00 20.00           O\n"
        )
        res = prepare_receptor(sample_pdb, target_symbol="EGFR")
        assert res["atoms_count"] == 1
        assert res["waters_removed"] == 1
        assert "HOH" not in res["clean_pdb"]
        assert "grid_box" in res


class TestDockingEngines:
    """Tests for AutoDock Vina and GNINA docking engine abstractions."""

    def test_autodock_vina_engine(self) -> None:
        """AutoDockVinaEngine returns valid binding energy and confidence."""
        engine = AutoDockVinaEngine()
        res = engine.dock("RECEPTOR_PDBQT", "LIGAND_PDBQT", {"center": [24.5, 12.3, 45.1]})
        assert res["binding_energy"] <= -4.0
        assert res["pose_rank"] == 1
        assert "native Vina not executed" in res["engine"]
        assert res["is_fallback"] is True

    def test_gnina_engine(self) -> None:
        """PlaceholderGninaEngine returns CNN binding energy score."""
        engine = PlaceholderGninaEngine()
        res = engine.dock("RECEPTOR_PDBQT", "LIGAND_PDBQT", {"center": [24.5, 12.3, 45.1]})
        assert res["binding_energy"] <= -5.0
        assert "native GNINA not executed" in res["engine"]
        assert res["is_fallback"] is True


class TestPoseAnalysis:
    """Tests for 3D binding pose interaction analysis."""

    def test_analyze_pose(self) -> None:
        """analyze_pose computes H-bonds, hydrophobic contact, and pi-stacking."""
        res = analyze_pose("RECEPTOR_PDB", "LIGAND_SDF", -9.4)
        assert res["binding_energy"] == -9.4
        assert len(res["hydrogen_bonds"]) >= 1
        assert len(res["hydrophobic"]) >= 1
        assert len(res["residue_contacts"]) >= 1


class TestDockingWorkflow:
    """Tests for complete dock_molecule workflow."""

    def test_dock_molecule_egfr(self) -> None:
        """dock_molecule returns full protein, ligand, docking, interactions, and viewer payload."""
        res = dock_molecule("CC(=O)OC1=CC=CC=C1C(=O)O", target_symbol_or_pdb="EGFR")
        assert "protein" in res
        assert "ligand" in res
        assert "docking" in res
        assert "interactions" in res
        assert "viewer" in res
        assert "summary" in res

        assert res["docking"]["binding_energy"] <= -4.0
        assert "receptor_pdb" in res["viewer"]
        assert "ligand_sdf" in res["viewer"]

    def test_generate_docking_summary(self) -> None:
        """generate_docking_summary produces factual text."""
        p = {"symbol": "EGFR", "pdb_id": "1M17"}
        lig = {"smiles": "CC(=O)O"}
        d = {"binding_energy": -9.4, "engine": "AutoDock Vina"}
        i = {
            "hydrogen_bonds": [{"residue": "MET793"}],
            "hydrophobic": [{"residue": "LEU718"}],
        }
        summary = generate_docking_summary(p, lig, d, i)
        assert "EGFR" in summary
        assert "reference score of -9.4" in summary
        assert "MET793" in summary
        assert "not a native docking energy" in summary


class TestMolecularDockingAPIEndpoint:
    """Tests for POST /api/v1/dock-molecule API endpoint."""

    def test_valid_docking_request(self, client: Any) -> None:
        """POST /api/v1/dock-molecule returns HTTP 200 with full docking payload."""
        payload = {
            "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
            "target_symbol": "EGFR",
        }
        response = client.post("/api/v1/dock-molecule", json=payload)
        assert response.status_code == 200

        data = response.get_json()
        assert "protein" in data
        assert "ligand" in data
        assert "docking" in data
        assert "interactions" in data
        assert "viewer" in data

    def test_backward_compatible_dock_endpoint(self, client: Any) -> None:
        """POST /api/dock-molecule should also succeed."""
        payload = {
            "smiles": "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O",
            "target_symbol": "COX2",
        }
        response = client.post("/api/dock-molecule", json=payload)
        assert response.status_code == 200

    def test_invalid_smiles_rejected(self, client: Any) -> None:
        """Invalid SMILES returns HTTP 400."""
        payload = {"smiles": "INVALID_SMILES"}
        response = client.post("/api/v1/dock-molecule", json=payload)
        assert response.status_code == 400

    def test_caching_behavior(self, client: Any) -> None:
        """Repeated docking request returns cached response."""
        payload = {"smiles": "CC(=O)O", "target_symbol": "HER2"}
        res1 = client.post("/api/v1/dock-molecule", json=payload)
        assert res1.status_code == 200

        res2 = client.post("/api/v1/dock-molecule", json=payload)
        assert res2.status_code == 200
        assert res1.get_json() == res2.get_json()

    def test_docking_response_schema(self) -> None:
        """DockingResponse schema dataclass conversion."""
        resp = DockingResponse(
            protein={"symbol": "EGFR"},
            ligand={"smiles": "CC(=O)O"},
            docking={"binding_energy": -9.4},
            interactions={"hydrogen_bonds": []},
            viewer={"receptor_pdb": "PDB_TEXT"},
            summary="Test summary",
        )
        d = resp.to_dict()
        assert d["docking"]["binding_energy"] == -9.4
        assert d["viewer"]["receptor_pdb"] == "PDB_TEXT"

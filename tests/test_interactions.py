"""
Drug-target interaction heuristic tests.

Tests the rule-based interaction detection with molecules that
trigger specific rules (aromatic, halogenated, polar, alkane).
"""

from rdkit import Chem  # type: ignore

from services.interaction_service import detect_interactions


class TestDetectInteractions:
    """Tests for the heuristic interaction detector."""

    def test_aspirin_has_hbond_targets(self) -> None:
        """Aspirin (has O atoms) should detect H-bond dependent targets."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        targets = detect_interactions(mol)
        names = [t["name"] for t in targets]
        assert "H-Bond Dependent Targets" in names

    def test_aspirin_has_lipophilic_pockets(self) -> None:
        """Aspirin (>4 carbons) should detect lipophilic pockets."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        targets = detect_interactions(mol)
        names = [t["name"] for t in targets]
        assert "Lipophilic Pockets" in names

    def test_aspirin_has_aromatic_targets(self) -> None:
        """Aspirin (aromatic ring) should detect aromatic stacking targets."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        targets = detect_interactions(mol)
        names = [t["name"] for t in targets]
        assert "Aromatic Stacking Targets" in names

    def test_chlorobenzene_has_halogen_targets(self) -> None:
        """Chlorobenzene (Cl atom) should detect halogen-binding sites."""
        mol = Chem.MolFromSmiles("Clc1ccccc1")
        targets = detect_interactions(mol)
        names = [t["name"] for t in targets]
        assert "Halogen-binding Sites" in names

    def test_methane_has_low_specificity(self) -> None:
        """Methane (no N, O, halogens, aromatics, <4 C) should get low specificity."""
        mol = Chem.MolFromSmiles("C")
        targets = detect_interactions(mol)
        assert len(targets) == 1
        assert targets[0]["name"] == "Low Specificity"
        assert targets[0]["conf"] == "low"

    def test_target_structure_has_required_keys(self) -> None:
        """Each target dict should contain all required keys."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        targets = detect_interactions(mol)
        required_keys = {"name", "cls", "aff", "conf", "col", "desc", "conf_desc"}
        for target in targets:
            for key in required_keys:
                assert key in target, f"Missing key '{key}' in target: {target['name']}"

    def test_affinity_values_are_valid(self) -> None:
        """Affinity values should be between 0 and 1."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        targets = detect_interactions(mol)
        for target in targets:
            assert 0 <= target["aff"] <= 1, f"Invalid affinity {target['aff']} for {target['name']}"

    def test_confidence_values_are_valid(self) -> None:
        """Confidence should be one of: high, med, low."""
        mol = Chem.MolFromSmiles("Clc1ccccc1")
        targets = detect_interactions(mol)
        valid_conf = {"high", "med", "low"}
        for target in targets:
            assert target["conf"] in valid_conf, f"Invalid confidence '{target['conf']}'"

    def test_fluorine_triggers_halogen_binding(self) -> None:
        """Fluorine should trigger halogen-binding detection."""
        mol = Chem.MolFromSmiles("Fc1ccccc1")
        targets = detect_interactions(mol)
        names = [t["name"] for t in targets]
        assert "Halogen-binding Sites" in names

    def test_pure_nitrogen_compound_triggers_hbond(self) -> None:
        """Pyridine (contains N, no O) should still trigger H-bond targets."""
        mol = Chem.MolFromSmiles("c1ccncc1")
        targets = detect_interactions(mol)
        names = [t["name"] for t in targets]
        assert "H-Bond Dependent Targets" in names

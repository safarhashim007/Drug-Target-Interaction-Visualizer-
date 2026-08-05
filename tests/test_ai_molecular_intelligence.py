"""
Tests for Version 3.0 — AI Molecular Intelligence Platform (Milestone 1).

Covers:
- Morgan ECFP4 Fingerprint generation & Tanimoto similarity
- Drug-likeness filters (Lipinski, Veber, Ghose, QED)
- SMARTS Functional Group Detection
- Reference Similarity Engine
- Evidence-based AI Explanation Engine
- API endpoint POST /api/v1/molecular-intelligence & /api/molecular-intelligence
- Input validation & caching
"""

from typing import Any

from rdkit import Chem  # type: ignore

from ai.druglikeness import (
    check_ghose,
    check_lipinski,
    check_veber,
    evaluate_drug_likeness,
)
from ai.explanation import generate_ai_summary
from ai.functional_groups import detect_functional_groups
from ai.similarity import (
    generate_fingerprint,
    search_reference_similarity,
    tanimoto_similarity,
)
from schemas.molecular_intelligence import MolecularIntelligenceResponse


class TestMolecularFingerprintsAndSimilarity:
    """Tests for Morgan fingerprints and Tanimoto similarity metrics."""

    def test_fingerprint_generation(self) -> None:
        """Morgan fingerprint bit vector should be generated successfully."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")  # Aspirin
        fp = generate_fingerprint(mol)
        assert fp is not None
        assert len(fp) == 2048

    def test_tanimoto_similarity_identical_molecules(self) -> None:
        """Identical molecules should have a Tanimoto similarity score of 1.0."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        fp1 = generate_fingerprint(mol)
        fp2 = generate_fingerprint(mol)
        score = tanimoto_similarity(fp1, fp2)
        assert score == 1.0

    def test_bulk_similarity_search(self) -> None:
        """Bulk reference search should return list sorted descending by similarity score."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")  # Aspirin
        results = search_reference_similarity(mol)
        assert len(results) >= 6
        assert results[0]["name"] == "Aspirin"
        assert results[0]["score"] == 1.0
        # Ensure descending sort
        scores = [r["score"] for r in results]
        assert scores == sorted(scores, reverse=True)


class TestDrugLikenessFilters:
    """Tests for Lipinski, Veber, Ghose, and QED evaluations."""

    def test_aspirin_drug_likeness(self) -> None:
        """Aspirin should pass Lipinski, Veber, Ghose and have high QED."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        res = evaluate_drug_likeness(mol)

        assert res["lipinski"]["passes"] is True
        assert res["lipinski"]["violations"] == 0
        assert res["veber"]["passes"] is True
        assert res["ghose"]["violations"] == 1  # 13 heavy atoms (< 20 threshold)
        assert res["qed"] > 0.5

    def test_lipinski_rule_violations(self) -> None:
        """Extremely large molecule should trigger Lipinski violations."""
        # Large peptide-like SMILES
        mol = Chem.MolFromSmiles("C" * 60 + "(=O)O")
        res = check_lipinski(mol)
        assert res["violations"] > 0

    def test_veber_rule(self) -> None:
        """Molecule with high rotatable bonds should trigger Veber violation."""
        mol = Chem.MolFromSmiles("CCCCCCCCCCCCCC(=O)O")
        res = check_veber(mol)
        assert res["violations"] >= 1

    def test_ghose_rule(self) -> None:
        """Small methane molecule should fail Ghose filter limits."""
        mol = Chem.MolFromSmiles("C")
        res = check_ghose(mol)
        assert res["passes"] is False


class TestFunctionalGroupDetection:
    """Tests for SMARTS-based chemical functional group detection."""

    def test_aspirin_functional_groups(self) -> None:
        """Aspirin should contain Ester, Carboxylic Acid, and Aromatic Ring."""
        mol = Chem.MolFromSmiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        groups = detect_functional_groups(mol)
        assert "Ester" in groups
        assert "Carboxylic Acid" in groups
        assert "Aromatic Ring" in groups

    def test_paracetamol_functional_groups(self) -> None:
        """Paracetamol should contain Phenol, Amide, and Aromatic Ring."""
        mol = Chem.MolFromSmiles("CC(=O)NC1=CC=C(O)C=C1")
        groups = detect_functional_groups(mol)
        assert "Phenol" in groups
        assert "Amide" in groups
        assert "Aromatic Ring" in groups


class TestAIExplanationEngine:
    """Tests for deterministic evidence-based AI summary generation."""

    def test_explanation_generation(self) -> None:
        """Summary should be evidence-based and factual."""
        descriptors = {"mw": 180.16, "logp": 1.19, "qed": 0.82}
        drug_likeness = {
            "lipinski": {"passes": True, "violations": 0},
            "veber": {"passes": True},
            "ghose": {"passes": True},
            "qed": 0.82,
        }
        groups = ["Ester", "Carboxylic Acid", "Aromatic Ring"]
        similar = [{"name": "Aspirin", "score": 1.0}]

        summary = generate_ai_summary(descriptors, drug_likeness, groups, similar)
        assert "Lipinski's Rule of Five with zero violations" in summary
        assert "QED score of 0.82" in summary
        assert "Ester" in summary
        assert "Aspirin" in summary

    def test_explanation_branch_coverage(self) -> None:
        """Test explanation generation across all QED ranges, violations, and similarity scores."""
        # Failing Lipinski, moderate QED, many functional groups, moderate similarity
        summary1 = generate_ai_summary(
            descriptors={"mw": 600.0, "logp": 6.0},
            drug_likeness={"lipinski": {"passes": False, "violations": 2}, "qed": 0.45},
            functional_groups=["Alcohol", "Amine", "Ether", "Ketone", "Aldehyde"],
            similar_compounds=[{"name": "Paracetamol", "score": 0.5}],
        )
        assert "fails Lipinski's Rule of Five with 2 violations" in summary1
        assert "moderate QED score of 0.45" in summary1
        assert "shares structural features with Paracetamol" in summary1

        # Lipinski 1 violation, low QED, no functional groups, low similarity
        summary2 = generate_ai_summary(
            descriptors={"mw": 520.0, "logp": 5.2},
            drug_likeness={"lipinski": {"passes": True, "violations": 1}, "qed": 0.20},
            functional_groups=[],
            similar_compounds=[{"name": "Metformin", "score": 0.1}],
        )
        assert "1 minor violation" in summary2
        assert "non-standard drug-like parameters" in summary2
        assert "simple hydrocarbon framework" in summary2
        assert "low similarity to common reference drugs" in summary2


class TestAIDescriptorsModule:
    """Tests for ai/descriptors.py module."""

    def test_ai_descriptors_wrapper(self) -> None:
        """parse_smiles and get_descriptors wrappers should function correctly."""
        from ai import descriptors

        mol = descriptors.parse_smiles("CC(=O)O")
        assert mol is not None
        desc = descriptors.get_descriptors(mol)
        assert "mw" in desc
        assert desc["mw"] > 0


class TestMolecularIntelligenceEndpoint:
    """Tests for POST /api/v1/molecular-intelligence API endpoint."""

    def test_valid_molecular_intelligence_request(self, client: Any) -> None:
        """POST /api/v1/molecular-intelligence should return complete intelligence payload."""
        payload = {"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"}
        response = client.post("/api/v1/molecular-intelligence", json=payload)
        assert response.status_code == 200

        data = response.get_json()
        assert "descriptors" in data
        assert "drug_likeness" in data
        assert "functional_groups" in data
        assert "similar_compounds" in data
        assert "ai_summary" in data

        assert data["drug_likeness"]["lipinski"]["passes"] is True
        assert len(data["similar_compounds"]) > 0
        assert data["similar_compounds"][0]["name"] == "Aspirin"

    def test_backward_compatible_endpoint(self, client: Any) -> None:
        """POST /api/molecular-intelligence should also succeed."""
        payload = {"smiles": "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O"}  # Ibuprofen
        response = client.post("/api/molecular-intelligence", json=payload)
        assert response.status_code == 200
        data = response.get_json()
        assert data["similar_compounds"][0]["name"] == "Ibuprofen"

    def test_invalid_smiles_rejected(self, client: Any) -> None:
        """Invalid SMILES string should return HTTP 400."""
        payload = {"smiles": "INVALID_SMILES_ABCXYZ"}
        response = client.post("/api/v1/molecular-intelligence", json=payload)
        assert response.status_code == 400
        data = response.get_json()
        assert "error" in data

    def test_empty_smiles_rejected(self, client: Any) -> None:
        """Empty SMILES payload should return HTTP 400."""
        payload = {"smiles": "   "}
        response = client.post("/api/v1/molecular-intelligence", json=payload)
        assert response.status_code == 400

    def test_caching_behavior(self, client: Any) -> None:
        """Subsequent request for same SMILES should return cached response."""
        payload = {"smiles": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"}  # Caffeine
        res1 = client.post("/api/v1/molecular-intelligence", json=payload)
        assert res1.status_code == 200

        res2 = client.post("/api/v1/molecular-intelligence", json=payload)
        assert res2.status_code == 200
        assert res1.get_json() == res2.get_json()

    def test_molecular_intelligence_response_schema(self) -> None:
        """MolecularIntelligenceResponse schema should export valid dict."""
        resp = MolecularIntelligenceResponse(
            descriptors={"mw": 100.0},
            drug_likeness={"qed": 0.8},
            functional_groups=["Alcohol"],
            similar_compounds=[{"name": "Aspirin", "score": 0.5}],
            ai_summary="Test summary",
        )
        d = resp.to_dict()
        assert d["descriptors"] == {"mw": 100.0}
        assert d["ai_summary"] == "Test summary"

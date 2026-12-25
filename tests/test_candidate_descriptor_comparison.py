"""SMILES-only batches use each molecule, with no network."""
import pytest
from intelligence.prioritization import prioritize_candidates
from utils.exceptions import ValidationError, InvalidSmilesError

ASPIRIN = "CC(=O)OC1=CC=CC=C1C(=O)O"

def test_smiles_only_candidates_use_distinct_real_descriptors():
    entries = [{"name": "Aspirin", "smiles": ASPIRIN}, {"name": "Ethanol", "smiles": "CCO"}]
    ranked = prioritize_candidates(entries, "COX2")
    by_name = {c.compound_name: c for c in ranked}
    assert by_name["Aspirin"].miis.components["drug_likeness"].normalized_score != by_name["Ethanol"].miis.components["drug_likeness"].normalized_score
    assert entries[0] == {"name": "Aspirin", "smiles": ASPIRIN}
    assert by_name["Aspirin"].miis.components["binding_affinity"].raw_value["pkd"] is None
    again = prioritize_candidates(list(reversed(entries)), "COX2")
    assert {c.compound_name: c.miis.score for c in again} == {c.compound_name: c.miis.score for c in ranked}

def test_identical_inputs_can_tie_without_forced_score_differences():
    ranked = prioritize_candidates([{"name": "A", "smiles": "CCO"}, {"name": "B", "smiles": "CCO"}], "COX2")
    assert ranked[0].miis.score == ranked[1].miis.score
    assert [c.rank for c in ranked] == [1, 1]

@pytest.mark.parametrize("candidate", [None, {}, {"smiles": ""}, {"smiles": "CCO", "analysis_results": []}, {"smiles": "CCO", "descriptors": {"mw": float("nan")}}])
def test_invalid_candidate_shapes_rejected(candidate):
    with pytest.raises(ValidationError):
        prioritize_candidates([candidate], "COX2")

def test_invalid_smiles_rejected():
    with pytest.raises(InvalidSmilesError):
        prioritize_candidates([{"name": "bad", "smiles": "INVALID_SMILES_123"}], "COX2")

def test_batch_endpoint_evaluates_smiles_and_rejects_invalid(client):
    response = client.post("/api/v1/intelligence/prioritize", json={
        "target": "COX2", "scoring_version": "MIIS-1.1",
        "candidates": [{"name": "Aspirin", "smiles": ASPIRIN}, {"name": "Ethanol", "smiles": "CCO"}],
    })
    assert response.status_code == 200
    rows = response.get_json()["prioritized_candidates"]
    assert len({row["druglikeness_normalized"] for row in rows}) == 2
    assert client.post("/api/v1/intelligence/prioritize", json={"candidates": [{"smiles": "INVALID_SMILES_123"}]}).status_code == 400

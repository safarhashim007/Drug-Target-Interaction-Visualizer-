"""Descriptor-only output must not manufacture evidence in MIIS rationale."""

from intelligence.prioritization import prioritize_candidates


def test_descriptor_only_rationale_labels_missing_evidence():
    result = prioritize_candidates([{"name": "Ethanol", "smiles": "CCO"}], "COX2")[0]
    text = " ".join(result.miis.explanations)
    assert "not evaluated" in text.lower()
    assert "Heuristic confidence" in text
    assert "target engagement is not established" in text
    for unsupported in [
        "Confirmed biophysical",
        "confirms favorable",
        "acceptable binding pose",
        "favorable safety",
        "verified computational",
    ]:
        assert unsupported.lower() not in text.lower()

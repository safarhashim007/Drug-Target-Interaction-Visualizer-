"""Synthetic byte fixtures exercise integrity checks, never a trained model."""
import json
import sys

import pytest

from scripts import verify_affinity_research_bundle as verifier


@pytest.fixture
def bundle(tmp_path):
    dataset = tmp_path / "dataset.csv"
    dataset.write_text("split,paffinity\ntrain,7\nvalidation,6\ntest,5\n")
    artifact = tmp_path / "artifact.joblib"
    # Deliberately not a serialised object: verification must never deserialize it.
    artifact.write_bytes(b"synthetic byte fixture only")
    manifest = tmp_path / "manifest.json"
    report = tmp_path / "evaluation.json"
    counts = {"train": 1, "validation": 1, "test": 1}
    manifest.write_text(json.dumps({
        "status": "curated_real_data_pending_independent_review",
        "version": "fixture",
        "counts": {"by_split": counts},
        "output": {"sha256": verifier.sha256_file(dataset)},
    }))
    report.write_text(json.dumps({
        "model_status": "research_only_not_deployable",
        "dataset_version": "fixture",
        "endpoint": "pKi (exact Ki measurements in nM transformed to -log10(M))",
        "algorithm": "ExtraTreesRegressor",
        "record_counts": counts,
        "artifact": {"sha256": verifier.sha256_file(artifact)},
    }))
    return dataset, manifest, artifact, report


def test_bundle_integrity_never_grants_runtime_approval(bundle, monkeypatch, capsys):
    result = verifier.verify_bundle(*bundle)
    assert result["status"] == "local_integrity_verified"
    assert result["runtime_approved"] is False
    args = ["verify"]
    for name, path in zip(("dataset", "manifest", "artifact", "report"), bundle):
        args += ["--" + name, str(path)]
    monkeypatch.setattr(sys, "argv", args)
    verifier.main()
    assert json.loads(capsys.readouterr().out) == result


@pytest.mark.parametrize("index,label", [(0, "dataset"), (2, "artifact")])
def test_modified_bytes_rejected(bundle, index, label):
    bundle[index].write_bytes(b"changed")
    with pytest.raises(ValueError, match=label + " SHA-256 mismatch"):
        verifier.verify_bundle(*bundle)


@pytest.mark.parametrize("key,value,message", [
    ("dataset_version", "wrong", "version mismatch"),
    ("endpoint", "IC50", "endpoint"),
    ("algorithm", "unknown", "algorithm"),
    ("record_counts", {}, "counts mismatch"),
    ("model_status", "approved", "research status"),
    ("artifact", {"sha256": "not a hash"}, "Invalid artifact"),
])
def test_inconsistent_report_rejected(bundle, key, value, message):
    report = json.loads(bundle[3].read_text())
    report[key] = value
    bundle[3].write_text(json.dumps(report))
    with pytest.raises(ValueError, match=message):
        verifier.verify_bundle(*bundle)

"""Check local research-bundle integrity without loading a serialized model.

This is a provenance check, not independent scientific validation or approval
for deployment. Never run joblib.load on an untrusted artifact.
"""

import argparse
import hashlib
import json
import re
from pathlib import Path


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_digest(path: Path, expected: str, label: str) -> None:
    if not isinstance(expected, str) or not re.fullmatch(r"[a-f0-9]{64}", expected):
        raise ValueError(f"Invalid {label} SHA-256")
    if sha256_file(path) != expected:
        raise ValueError(f"{label} SHA-256 mismatch")


def verify_bundle(dataset: Path, manifest_path: Path, artifact: Path, report_path: Path) -> dict:
    """Match the frozen dataset and model bytes against the recorded local metadata."""
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    report = json.loads(report_path.read_text(encoding="utf-8"))
    if manifest.get("status") != "curated_real_data_pending_independent_review":
        raise ValueError("Unexpected research manifest status")
    if report.get("model_status") != "research_only_not_deployable":
        raise ValueError("Unexpected model research status")
    if not manifest.get("version") or manifest["version"] != report.get("dataset_version"):
        raise ValueError("Dataset version mismatch")
    if report.get("endpoint") != "pKi (exact Ki measurements in nM transformed to -log10(M))":
        raise ValueError("Unexpected affinity endpoint")
    if report.get("algorithm") != "ExtraTreesRegressor":
        raise ValueError("Unexpected baseline algorithm")
    if manifest["counts"]["by_split"] != report.get("record_counts"):
        raise ValueError("Split record counts mismatch")
    verify_digest(dataset, manifest["output"]["sha256"], "dataset")
    verify_digest(artifact, report["artifact"]["sha256"], "artifact")
    return {
        "status": "local_integrity_verified",
        "dataset_version": manifest["version"],
        "dataset_sha256": manifest["output"]["sha256"],
        "artifact_sha256": report["artifact"]["sha256"],
        "runtime_approved": False,
        "limitations": (
            "Matches the supplied metadata; does not authenticate its author, establish "
            "training lineage independently, or validate predictive performance."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("dataset", "manifest", "artifact", "report"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    try:
        result = verify_bundle(args.dataset, args.manifest, args.artifact, args.report)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.exit(1, f"Bundle verification failed: {exc}\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

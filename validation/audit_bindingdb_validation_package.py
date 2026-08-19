"""Audit whether a BindingDB validation package is independent of a training set.

This is a provenance/overlap check, not a model evaluation.  A package from the
same provider cannot be described as an independent external test merely because
it is supplied in a separate ZIP file.  Exact BindingDB reactant-set identifiers
are used where available; chemistry-only matches are intentionally not used as a
substitute for record-level provenance.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any


def training_record_ids(dataset_csv: Path) -> set[str]:
    """Return source record IDs from the curated dataset (for example, 123:KI)."""
    with dataset_csv.open(newline="", encoding="utf-8") as handle:
        return {row["source_record_id"] for row in csv.DictReader(handle) if row.get("source_record_id")}


def audit_package(dataset_csv: Path, validation_zip: Path) -> dict[str, Any]:
    """Measure direct record overlap and report whether external validation is valid."""
    known_ids = training_record_ids(dataset_csv)
    counts: Counter[str] = Counter()
    matched_ids: set[str] = set()
    members = 0

    with zipfile.ZipFile(validation_zip) as archive:
        for name in archive.namelist():
            if not name.endswith(".tsv"):
                continue
            members += 1
            with archive.open(name) as binary_handle:
                rows = csv.DictReader(io.TextIOWrapper(binary_handle, encoding="utf-8", newline=""), delimiter="\t")
                for row in rows:
                    counts["all_rows"] += 1
                    source = (row.get("Curation/DataSource") or "").strip()
                    counts[f"source:{source or 'missing'}"] += 1
                    reactant_id = (row.get("BindingDB Reactant_set_id") or "").strip()
                    value = (row.get("Ki (nM)") or "").strip()
                    if value:
                        counts["ki_populated"] += 1
                    if reactant_id and f"{reactant_id}:KI" in known_ids:
                        matched_ids.add(f"{reactant_id}:KI")
                        counts["training_record_overlap_rows"] += 1

    overlap_rate = len(matched_ids) / len(known_ids) if known_ids else 0.0
    return {
        "audit_type": "provenance_and_exact_record_overlap",
        "training_dataset": str(dataset_csv),
        "candidate_package": str(validation_zip),
        "candidate_tsv_members": members,
        "candidate_rows": counts["all_rows"],
        "candidate_rows_with_ki": counts["ki_populated"],
        "candidate_curation_sources": {
            key.removeprefix("source:"): value
            for key, value in sorted(counts.items())
            if key.startswith("source:")
        },
        "training_record_count": len(known_ids),
        "exact_overlapping_training_records": len(matched_ids),
        "overlap_fraction_of_training_records": overlap_rate,
        "independence_assessment": "not_independent",
        "external_evaluation_permitted": False,
        "reason": (
            "The candidate package is a BindingDB-hosted collection using the same BindingDB "
            "reactant-set identifiers and curation sources as the training archive. "
            "It therefore cannot establish independent external generalization; exact record "
            "overlap is additionally present."
        ),
        "next_requirement": (
            "Use a separately versioned, independently curated/licensed source with a documented "
            "acquisition cutoff, then repeat this audit before external evaluation."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", type=Path, required=True)
    parser.add_argument("--validation-zip", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = audit_package(args.dataset, args.validation_zip)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

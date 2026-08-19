"""Download a reproducible, narrowly scoped ChEMBL Ki candidate snapshot.

The output is intentionally a *candidate* external source. It must pass the
separate cross-source overlap audit before it is used for any model evaluation.
Only the fields needed for provenance and later curation are retained.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests


API_URL = "https://www.ebi.ac.uk/chembl/api/data/activity.json"
FIELDS = "activity_id,canonical_smiles,standard_value,standard_units,target_chembl_id,document_chembl_id,molecule_chembl_id"
PARAMS = {
    "standard_type": "Ki",
    "standard_relation": "=",
    "assay_type": "B",
    "target_organism": "Homo sapiens",
    "limit": 1000,
    "only": FIELDS,
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def download(output_path: Path, manifest_path: Path, max_records: int | None = None) -> dict[str, Any]:
    """Fetch all pages once, refusing to append to a partial/moving snapshot."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if output_path.exists():
        raise FileExistsError(f"refusing to overwrite existing snapshot: {output_path}")
    temporary_path = output_path.with_suffix(output_path.suffix + ".partial")
    records = sum(1 for _ in temporary_path.open(encoding="utf-8")) if temporary_path.exists() else 0
    if max_records is not None and records > max_records:
        raise ValueError("incomplete download exceeds requested fixed size")
    session = requests.Session()
    initial_params = {**PARAMS, "offset": records}
    response = session.get(API_URL, params=initial_params, timeout=60)
    response.raise_for_status()
    first_page = response.json()
    total = int(first_page["page_meta"]["total_count"])
    pages = records // int(PARAMS["limit"])
    next_url: str | None = response.url

    with temporary_path.open("a" if temporary_path.exists() else "x", encoding="utf-8") as handle:
        while next_url:
            page_response = response if pages == 0 else session.get(next_url, timeout=60)
            page_response.raise_for_status()
            page = first_page if pages == 0 else page_response.json()
            for activity in page["activities"]:
                if max_records is not None and records >= max_records:
                    break
                handle.write(json.dumps(activity, sort_keys=True) + "\n")
                records += 1
            pages += 1
            if max_records is not None and records >= max_records:
                next_url = None
                break
            relative_next = page["page_meta"].get("next")
            next_url = f"https://www.ebi.ac.uk{relative_next}" if relative_next else None
            if pages % 25 == 0 or not next_url:
                print(f"downloaded {records}/{total} records ({pages} pages)", flush=True)

    temporary_path.replace(output_path)
    manifest = {
        "dataset": "ChEMBL API activity candidate",
        "status": "downloaded_candidate_pending_cross_source_overlap_audit",
        "retrieved_at": datetime.now(timezone.utc).isoformat(),
        "api_url": API_URL,
        "query": PARAMS,
        "records": records,
        "pages": pages,
        "max_records": max_records,
        "snapshot": {"path": str(output_path), "sha256": sha256_file(output_path)},
        "license_requirement": "ChEMBL data is CC BY-SA 3.0; retain attribution, release/version context, and obtain commercial/legal review before product use.",
        "not_yet_permitted": "This snapshot must not be described as independent external validation until a compound-target and source-document overlap audit passes.",
    }
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--max-records", type=int, default=None, help="Fixed pilot size; omit only for a complete export.")
    args = parser.parse_args()
    print(json.dumps(download(args.output, args.manifest, args.max_records), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

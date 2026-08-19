"""Build a versioned BindingDB-curated human Ki/Kd snapshot from a local CSV export."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))

from ml.datasets.affinity_curation import build_bindingdb_articles_dataset, build_versioned_dataset


def main() -> None:
    parser = argparse.ArgumentParser(description="Create a versioned, scaffold-disjoint real affinity dataset.")
    parser.add_argument("--source", type=Path, required=True, help="BindingDB-curated CSV snapshot; do not mix ChEMBL-curated rows.")
    parser.add_argument("--output-dir", type=Path, default=Path("data/real/affinity/processed"))
    parser.add_argument("--version", required=True, help="Immutable dataset version, for example 2026.08.20-r1")
    parser.add_argument("--seed", type=int, default=20260820)
    args = parser.parse_args()
    builder = build_bindingdb_articles_dataset if args.source.suffix.lower() == ".zip" else build_versioned_dataset
    manifest = builder(args.source, args.output_dir, args.version, args.seed)
    print(json.dumps(manifest, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

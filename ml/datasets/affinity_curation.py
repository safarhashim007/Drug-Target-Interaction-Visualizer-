"""Versioned curation and scaffold-disjoint splitting for real affinity data.

The module intentionally accepts a local source snapshot rather than downloading a
moving API response. A run records source hashes, licensing, filter decisions and
split assignments so that an experiment can be reproduced and audited.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import zipfile
from collections import Counter
from datetime import datetime, timezone
from io import TextIOWrapper
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Tuple

from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold


REQUIRED_COLUMNS = {
    "source_record_id", "smiles", "target_uniprot", "affinity_type", "affinity_value",
    "affinity_unit", "relation", "assay_organism", "source_dataset", "source_release",
    "source_license", "source_url", "publication_id",
}
# Keep one endpoint only. Mixing Ki and Kd would make the regression target ambiguous.
ALLOWED_AFFINITY_TYPES = {"KI"}
UNIT_TO_MOLAR = {"PM": 1e-12, "NM": 1e-9, "UM": 1e-6, "µM": 1e-6, "MM": 1e-3, "M": 1.0}
STANDARD_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")


class DatasetCurationError(ValueError):
    """Raised when a claimed real dataset is incomplete or scientifically unsuitable."""


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def canonicalize_smiles(smiles: str) -> Tuple[str, str]:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise DatasetCurationError("invalid SMILES")
    canonical = Chem.MolToSmiles(mol, canonical=True)
    scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or canonical
    return canonical, scaffold


def to_paffinity(value: str, unit: str) -> float:
    try:
        numeric_value = float(value)
    except (TypeError, ValueError) as exc:
        raise DatasetCurationError("non-numeric affinity value") from exc
    multiplier = UNIT_TO_MOLAR.get(unit.strip().upper())
    if numeric_value <= 0 or multiplier is None:
        raise DatasetCurationError("invalid affinity value or unit")
    return round(-math.log10(numeric_value * multiplier), 6)


def curate_affinity_rows(rows: Iterable[Mapping[str, str]]) -> Tuple[List[Dict[str, Any]], Counter[str]]:
    """Filter to directly comparable human Ki/Kd measurements and canonicalize chemistry."""
    curated: List[Dict[str, Any]] = []
    exclusions: Counter[str] = Counter()
    seen: set[Tuple[str, str, str]] = set()
    for raw in rows:
        missing = REQUIRED_COLUMNS.difference(raw.keys())
        if missing:
            raise DatasetCurationError(f"source row misses required columns: {sorted(missing)}")
        if raw["source_dataset"].strip().lower() != "bindingdb":
            exclusions["source_not_bindingdb"] += 1
            continue
        if not raw["target_uniprot"].strip():
            exclusions["missing_target_uniprot"] += 1
            continue
        if raw["affinity_type"].strip().upper() not in ALLOWED_AFFINITY_TYPES:
            exclusions["unsupported_affinity_type"] += 1
            continue
        if raw["relation"].strip() != "=":
            exclusions["censored_measurement"] += 1
            continue
        if raw["assay_organism"].strip().lower() not in {"homo sapiens", "human"}:
            exclusions["non_human_assay"] += 1
            continue
        try:
            smiles, scaffold = canonicalize_smiles(raw["smiles"])
            paffinity = to_paffinity(raw["affinity_value"], raw["affinity_unit"])
        except DatasetCurationError as exc:
            exclusions[str(exc)] += 1
            continue
        target_sequence = re.sub(r"[^A-Za-z]", "", raw.get("target_sequence", "")).upper()
        if "target_sequence" in raw and (len(target_sequence) < 5 or not set(target_sequence).issubset(STANDARD_AMINO_ACIDS)):
            exclusions["invalid_target_sequence"] += 1
            continue
        key = (smiles, raw["target_uniprot"].strip().upper(), raw["affinity_type"].strip().upper())
        if key in seen:
            exclusions["duplicate_compound_target_measurement"] += 1
            continue
        seen.add(key)
        curated.append({
            "source_record_id": raw["source_record_id"].strip(),
            "smiles": smiles,
            "scaffold": scaffold,
            "target_uniprot": raw["target_uniprot"].strip().upper(),
            "target_sequence": target_sequence,
            "affinity_type": raw["affinity_type"].strip().upper(),
            "paffinity": paffinity,
            "publication_id": raw["publication_id"].strip(),
            "source_dataset": "BindingDB",
            "source_release": raw["source_release"].strip(),
            "source_license": raw["source_license"].strip(),
            "source_url": raw["source_url"].strip(),
        })
    if not curated:
        raise DatasetCurationError("no rows survived curation")
    return curated, exclusions


def _bindingdb_measurement(value: str) -> Tuple[str, str] | None:
    """Convert a native BindingDB value into an exact-value relation/value pair."""
    cleaned = (value or "").strip().replace(",", "")
    if not cleaned:
        return None
    match = re.fullmatch(r"(<=|>=|<|>|=)?\s*([0-9]*\.?[0-9]+)", cleaned)
    if not match:
        return None
    return match.group(1) or "=", match.group(2)


def iter_bindingdb_articles_archive(archive_path: Path) -> Iterable[Dict[str, str]]:
    """Yield normalized source rows from BindingDB's curated-articles TSV ZIP."""
    release_match = re.search(r"_(\d{6})_tsv\.zip$", archive_path.name)
    if release_match is None:
        raise DatasetCurationError("archive name does not contain a BindingDB release identifier")
    release = release_match.group(1)
    with zipfile.ZipFile(archive_path) as archive:
        tsv_members = [name for name in archive.namelist() if name.lower().endswith(".tsv")]
        if len(tsv_members) != 1:
            raise DatasetCurationError("expected exactly one TSV member in BindingDB archive")
        with archive.open(tsv_members[0]) as binary, TextIOWrapper(binary, encoding="utf-8", newline="") as text:
            reader = csv.DictReader(text, delimiter="\t")
            required_native = {
                "BindingDB Reactant_set_id", "Ligand SMILES", "Target Source Organism According to Curator or DataSource",
                "Ki (nM)", "Kd (nM)", "Curation/DataSource", "Article DOI", "PMID",
                "UniProt (SwissProt) Primary ID of Target Chain 1", "BindingDB Target Chain Sequence 1",
                "Number of Protein Chains in Target (>1 implies a multichain complex)",
            }
            if reader.fieldnames is None or not required_native.issubset(reader.fieldnames):
                raise DatasetCurationError("unexpected BindingDB native TSV schema")
            for raw in reader:
                if raw["Curation/DataSource"].strip() != "Curated from the literature by BindingDB":
                    continue
                if raw["Number of Protein Chains in Target (>1 implies a multichain complex)"].strip() != "1":
                    continue
                for affinity_type, native_column in (("KI", "Ki (nM)"),):
                    measurement = _bindingdb_measurement(raw[native_column])
                    if measurement is None:
                        continue
                    relation, value = measurement
                    publication = raw["PMID"].strip() or raw["Article DOI"].strip()
                    yield {
                        "source_record_id": f"{raw['BindingDB Reactant_set_id'].strip()}:{affinity_type}",
                        "smiles": raw["Ligand SMILES"],
                        "target_uniprot": raw["UniProt (SwissProt) Primary ID of Target Chain 1"],
                        "target_sequence": raw["BindingDB Target Chain Sequence 1"],
                        "affinity_type": affinity_type,
                        "affinity_value": value,
                        "affinity_unit": "nM",
                        "relation": relation,
                        "assay_organism": raw["Target Source Organism According to Curator or DataSource"],
                        "source_dataset": "BindingDB",
                        "source_release": f"BindingDB-{release}",
                        "source_license": "CC BY 4.0 (BindingDB-curated data)",
                        "source_url": "https://www.bindingdb.org/rwd/bind/chemsearch/marvin/Download.jsp",
                        "publication_id": publication,
                    }


def assign_scaffold_split(scaffold: str, seed: int = 20260820) -> str:
    """Deterministically assign a scaffold to train/validation/test with no scaffold leakage."""
    digest = hashlib.sha256(f"{seed}:{scaffold}".encode()).digest()[0]
    bucket = digest / 255.0
    if bucket < 0.80:
        return "train"
    if bucket < 0.90:
        return "validation"
    return "test"


def build_versioned_dataset(source_csv: Path, output_dir: Path, version: str, seed: int = 20260820) -> Dict[str, Any]:
    """Create a hashed curated snapshot and scaffold-disjoint split manifest."""
    with source_csv.open(newline="", encoding="utf-8") as handle:
        raw_rows = list(csv.DictReader(handle))
    curated, exclusions = curate_affinity_rows(raw_rows)
    for row in curated:
        row["split"] = assign_scaffold_split(row["scaffold"], seed)

    split_scaffolds: Dict[str, set[str]] = {"train": set(), "validation": set(), "test": set()}
    for row in curated:
        split_scaffolds[row["split"]].add(row["scaffold"])
    if any(split_scaffolds[a].intersection(split_scaffolds[b]) for a in split_scaffolds for b in split_scaffolds if a != b):
        raise DatasetCurationError("scaffold leakage detected")

    output_dir.mkdir(parents=True, exist_ok=True)
    dataset_path = output_dir / f"bindingdb_affinity_{version}.csv"
    fields = list(curated[0].keys())
    with dataset_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(curated)
    manifest = {
        "name": "bindingdb_human_ki_kd_affinity",
        "version": version,
        "created_at": datetime.now(timezone.utc).isoformat(),
        "source": {
            "path": str(source_csv), "sha256": sha256_file(source_csv), "dataset": "BindingDB",
            "license_requirement": "Use only BindingDB-curated rows and retain BindingDB attribution; exclude ChEMBL-curated rows unless ShareAlike obligations are accepted.",
        },
        "curation": {"organism": "Homo sapiens", "affinity_types": sorted(ALLOWED_AFFINITY_TYPES), "relation": "=", "deduplication": "canonical_smiles,target_uniprot,affinity_type"},
        "split": {"strategy": "global Bemis-Murcko scaffold-disjoint hash split", "seed": seed, "ratios": {"train": 0.80, "validation": 0.10, "test": 0.10}},
        "counts": {"raw": len(raw_rows), "curated": len(curated), "by_split": dict(Counter(row["split"] for row in curated)), "unique_scaffolds": {name: len(values) for name, values in split_scaffolds.items()}},
        "exclusions": dict(exclusions), "output": {"path": str(dataset_path), "sha256": sha256_file(dataset_path)},
        "status": "curated_real_data_pending_independent_review",
    }
    manifest_path = output_dir / f"bindingdb_affinity_{version}.manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return manifest


def build_bindingdb_articles_dataset(archive_path: Path, output_dir: Path, version: str, seed: int = 20260820) -> Dict[str, Any]:
    """Create a versioned dataset directly from BindingDB's curated-articles archive."""
    rows = list(iter_bindingdb_articles_archive(archive_path))
    curated, exclusions = curate_affinity_rows(rows)
    for row in curated:
        row["split"] = assign_scaffold_split(row["scaffold"], seed)
    split_scaffolds: Dict[str, set[str]] = {"train": set(), "validation": set(), "test": set()}
    for row in curated:
        split_scaffolds[row["split"]].add(row["scaffold"])
    if any(split_scaffolds[a].intersection(split_scaffolds[b]) for a in split_scaffolds for b in split_scaffolds if a != b):
        raise DatasetCurationError("scaffold leakage detected")

    output_dir.mkdir(parents=True, exist_ok=True)
    dataset_path = output_dir / f"bindingdb_affinity_{version}.csv"
    fields = list(curated[0].keys())
    with dataset_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(curated)
    manifest = {
        "name": "bindingdb_human_single_protein_ki_affinity", "version": version,
        "created_at": datetime.now(timezone.utc).isoformat(),
        "source": {"path": str(archive_path), "sha256": sha256_file(archive_path), "dataset": "BindingDB curated articles", "release": archive_path.name,
                   "license_requirement": "BindingDB-curated rows only; retain BindingDB attribution and changed-data notice."},
        "curation": {"organism": "Homo sapiens", "protein_complexity": "single chain only", "affinity_types": sorted(ALLOWED_AFFINITY_TYPES), "relation": "=", "deduplication": "canonical_smiles,target_uniprot,affinity_type"},
        "split": {"strategy": "global Bemis-Murcko scaffold-disjoint hash split", "seed": seed, "ratios": {"train": 0.80, "validation": 0.10, "test": 0.10}},
        "counts": {"source_measurements": len(rows), "curated": len(curated), "by_split": dict(Counter(row["split"] for row in curated)), "unique_scaffolds": {name: len(values) for name, values in split_scaffolds.items()}},
        "exclusions": dict(exclusions), "output": {"path": str(dataset_path), "sha256": sha256_file(dataset_path)},
        "status": "curated_real_data_pending_independent_review",
    }
    manifest_path = output_dir / f"bindingdb_affinity_{version}.manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return manifest

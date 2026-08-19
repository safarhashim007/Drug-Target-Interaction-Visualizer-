"""Tests for the versioned, scaffold-disjoint real affinity dataset pipeline."""

from __future__ import annotations

import csv
import json
import zipfile
from pathlib import Path

from ml.datasets.affinity_curation import build_bindingdb_articles_dataset, build_versioned_dataset, curate_affinity_rows
from validation.heldout_evaluation import validate_heldout_dataset


def _row(record_id: str, smiles: str, affinity_type: str = "Ki") -> dict[str, str]:
    return {
        "source_record_id": record_id, "smiles": smiles, "target_uniprot": "P00533",
        "affinity_type": affinity_type, "affinity_value": "10", "affinity_unit": "nM",
        "relation": "=", "assay_organism": "Homo sapiens", "source_dataset": "BindingDB",
        "source_release": "snapshot-2026-08", "source_license": "CC BY 4.0",
        "source_url": "https://www.bindingdb.org/", "publication_id": "PMID:123",
    }


def test_curation_excludes_mixed_endpoints_and_non_bindingdb_rows():
    accepted, exclusions = curate_affinity_rows([
        _row("1", "c1ccccc1"),
        _row("2", "CCO", affinity_type="IC50"),
        {**_row("3", "CCN"), "source_dataset": "ChEMBL"},
    ])
    assert len(accepted) == 1
    assert accepted[0]["paffinity"] == 8.0
    assert exclusions["unsupported_affinity_type"] == 1
    assert exclusions["source_not_bindingdb"] == 1


def test_versioned_dataset_records_hashes_and_scaffold_disjoint_splits(tmp_path: Path):
    source = tmp_path / "bindingdb.csv"
    rows = [_row(str(i), smiles) for i, smiles in enumerate([
        "c1ccccc1", "CCO", "CCN", "CC(=O)O", "c1ccncc1", "CCCl", "CCBr", "CCCO", "CC(C)O", "CC(C)N",
        "COC", "CCS", "CCCC", "CC=O", "CC#N", "C1CC1", "C1CCC1", "C1CCOC1", "CO", "CN",
    ])]
    with source.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    manifest = build_versioned_dataset(source, tmp_path / "processed", "2026.08.20-r1", seed=7)
    dataset = tmp_path / "processed" / "bindingdb_affinity_2026.08.20-r1.csv"
    manifest_path = tmp_path / "processed" / "bindingdb_affinity_2026.08.20-r1.manifest.json"
    assert manifest["output"]["sha256"]
    assert json.loads(manifest_path.read_text())["source"]["sha256"]
    preflight = validate_heldout_dataset(dataset, manifest_path)
    assert preflight["status"] == "preflight_passed"


def test_native_bindingdb_archive_is_converted_without_ic50_rows(tmp_path: Path):
    archive = tmp_path / "BindingDB_BindingDB_Articles_202608_tsv.zip"
    header = ["BindingDB Reactant_set_id", "Ligand SMILES", "Target Source Organism According to Curator or DataSource", "Ki (nM)", "Kd (nM)", "Curation/DataSource", "Article DOI", "PMID", "UniProt (SwissProt) Primary ID of Target Chain 1", "BindingDB Target Chain Sequence 1", "Number of Protein Chains in Target (>1 implies a multichain complex)"]
    rows = [header, ["1", "c1ccccc1", "Homo sapiens", "10", "", "Curated from the literature by BindingDB", "10.1/test", "123", "P00533", "ACDEFGHIK", "1"], ["2", "CCO", "Homo sapiens", "", "20", "Curated from the literature by BindingDB", "10.1/test", "124", "P00533", "ACDEFGHIK", "1"], ["3", "CCN", "Homo sapiens", "", "", "Curated from the literature by BindingDB", "10.1/test", "125", "P00533", "ACDEFGHIK", "1"]]
    tsv = "\n".join("\t".join(row) for row in rows) + "\n"
    with zipfile.ZipFile(archive, "w") as zipped:
        zipped.writestr("BindingDB_BindingDB_Articles.tsv", tsv)
    manifest = build_bindingdb_articles_dataset(archive, tmp_path / "processed", "2026.08.20-r1", seed=7)
    assert manifest["counts"]["source_measurements"] == 1
    assert manifest["counts"]["curated"] == 1

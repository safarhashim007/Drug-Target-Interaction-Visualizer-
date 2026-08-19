# Real Binding-Affinity Dataset Protocol

This directory is intentionally empty of bioactivity records. A real data snapshot is fetched under its upstream terms, reviewed, hashed and then processed locally; it is not fabricated, silently fetched from a mutable API, or committed as if it were licence-free.

## Approved starting source

Use **BindingDB-curated** human records with exact single-protein `Ki` measurements only. `Kd` and `IC50` are intentionally excluded so the regression target remains a single endpoint. BindingDB-curated data is CC BY 4.0 according to BindingDB's 2024 publication; retain attribution and changed-data notices. Exclude rows identified as ChEMBL-curated unless the project explicitly accepts ChEMBL's CC BY-SA 3.0 obligations. Do not use PDBBind files without separate redistribution permission.

The source CSV must contain: `source_record_id`, `smiles`, `target_uniprot`, `affinity_type`, `affinity_value`, `affinity_unit`, `relation`, `assay_organism`, `source_dataset`, `source_release`, `source_license`, `source_url`, and `publication_id`.

## Curation and split

1. Store the untouched source export outside Git at `data/real/affinity/raw/`.
2. Record its release identifier, URL, licence, retrieval date and SHA-256 in the source CSV fields and generated manifest.
3. Run `python3 scripts/build_real_affinity_dataset.py --source data/real/affinity/raw/<snapshot>.csv --version <immutable-version>`.
4. Review exclusions, exact-measurement-only filtering and the generated manifest before training.
5. Use only `train` for fitting, `validation` for selection, and the scaffold-disjoint `test` split exactly once for final reporting. Never tune after reading the test metrics.

## Required reporting

Report the dataset version/hash, source/release/licence, record and scaffold counts, target distribution, train/validation/test metrics, scaffold overlap (must be zero), and applicability-domain coverage. A model is not deployable until an independent reviewer signs off on this manifest and its held-out evaluation.

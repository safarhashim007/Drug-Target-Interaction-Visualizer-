# Molevia research-only affinity recovery — 2026.12.25-r1

BindingDB (https://www.bindingdb.org), curated-articles release 202612, retrieved 2026-12-25. BindingDB-curated data: CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Data changed by filtering human single-chain Ki measurements, canonicalizing, deduplicating, converting to pKi and globally splitting by Bemis-Murcko scaffold. No ChEMBL-curated records included. Original source: https://www.bindingdb.org/rwd/bind/downloads/BindingDB_BindingDB_Articles_202612_tsv.zip

Source archive SHA-256: 46d8c7b8f576399a8279f54d9b69f11a2eb2be774ceb2a855189ac6eeb400669
Published MD5: 561edc60b532e65793a544e9617a7397 (matched).
Original August archive returned HTTP 404. The December archive has different source bytes. A diagnostic in-memory substitution of the release field alone (BindingDB-202612 to BindingDB-202608, 11,980 occurrences) yielded the exact historical curated dataset SHA-256, 3b23cabd27015107a57aaf11aee146d7d1f7e8a5393a6f3be7d8572c6df0a5d7. The actual reconstructed CSV retains the correct December provenance. This is a reproduction, not a new independent test.

Training code: Molevia main 93c63072253f470e19baddd8f06fa2d4bc7a0049; ExtraTreesRegressor, 400 trees, min_samples_leaf=2, max_features=0.5, random_state=20260820, n_jobs=-1. Python 3.12.16, RDKit 2026.9.3, NumPy 2.3.5, SciPy 1.17.0, scikit-learn 1.9.0, joblib 1.5.3. No hyperparameter search or test-set tuning. Results: 0.6774 held-out MAE, 0.8927 RMSE, 0.7240 Spearman, 94.23% empirical interval coverage (90% nominal; validation residual quantile 1.7679 pKi). The historical results were 0.6770, 0.8918, 0.7251, 94.15% respectively; numerical reproduction is close but not exact. The model is a research-only artifact, not approved for runtime or clinical use. Independent scientific review, a separately curated/licensed external evaluation and prospective experimental study remain required.

The manifest and evaluation JSON preserve original local run paths. The raw source, curated CSV and trained artifact are not committed. The recovery bundle is retained separately; use explicit paths when verifying. Do not commit the archive, curated CSV or model artifact to Git. Do not deserialize untrusted joblib artifacts.

Verify from the project root (after copying the data and models directories into the project):
python scripts/verify_affinity_research_bundle.py --dataset data/real/affinity/processed/bindingdb_affinity_2026.12.25-r1.csv --manifest data/real/affinity/processed/bindingdb_affinity_2026.12.25-r1.manifest.json --artifact models/research/binding_affinity_2026.12.25-r1.joblib --report models/research/binding_affinity_2026.12.25-r1.evaluation.json

Research-only. Not a medical, clinical, assay or prospective prediction claim.

# Real-data affinity baseline: r2

**Status: research-only internal held-out evaluation. Not an externally validated
model and not loaded by the product runtime.**

## Dataset

The r2 dataset was created on 2026-08-20 from the locally downloaded
`BindingDB_BindingDB_Articles_202608_tsv.zip` archive. It retains only
BindingDB literature-curated, human, single-protein-chain measurements with an
exact numerical **Ki** value. It does not pool Ki, Kd, IC50, or censored values.

| Item | Value |
| --- | ---: |
| Curated records | 11,980 |
| Training records | 9,594 |
| Validation records | 1,155 |
| Held-out test records | 1,231 |
| Training scaffolds | 2,108 |
| Validation scaffolds | 270 |
| Test scaffolds | 287 |
| Test targets | 174 |

The data is split globally by Bemis-Murcko scaffold before fitting. The held-out
test labels are read once for final metrics; validation residuals calibrate the
prediction interval. Dataset lineage, exclusions, hashes, and split parameters
are in the adjacent r2 manifest.

## Model and held-out result

The baseline is an ExtraTrees regressor using Molevia's existing compound and
sequence-derived feature representation. It predicts pKi only.

| Split | MAE | RMSE | Spearman rho |
| --- | ---: | ---: | ---: |
| Validation | 0.8024 | 1.0702 | 0.6693 |
| Held-out test | 0.6770 | 0.8918 | 0.7251 |

The 90% split-conformal interval was calibrated on validation residuals. Its
empirical coverage on the held-out test was 94.15%. This is a coverage check,
not proof of clinical, assay, or prospective calibration.

## External-validation check

The locally downloaded `BindingDBValidationSets.zip` is **not an independent
external test set**. Its rows come from the same BindingDB-hosted ecosystem and
share 1,852 exact BindingDB source records with the r2 training set. The
machine-readable audit is
[`results/bindingdb_validation_package_audit.json`](results/bindingdb_validation_package_audit.json).

## Remaining requirements before product use

1. Independent scientific review of curation decisions and endpoint scope.
2. An independently curated, separately versioned and licensed external dataset
   with a documented temporal acquisition cutoff and no training overlap.
3. Evaluation on that dataset, plus a prospective experimental test appropriate
   to the intended assay domain.
4. Governance approval before any runtime model integration or commercial claim.

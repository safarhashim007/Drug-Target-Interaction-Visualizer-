# Held-Out Evaluation Protocol

This is the gate before any new binding-affinity model can be called predictive.

1. Freeze a versioned real-data manifest created by `build_real_affinity_dataset.py`; record its source hash and licence.
2. Have an independent reviewer approve source eligibility, exclusions and attribution before training.
3. Fit only on `train`. Select featurization, hyperparameters, calibration and applicability-domain thresholds only on `validation`.
4. Run `validate_heldout_dataset()` before opening test labels. It requires non-empty splits and zero Bemis-Murcko scaffold overlap.
5. Evaluate the frozen candidate once on `test`. Report RMSE/MAE and Spearman for regression; add thresholded classification metrics only when the threshold was fixed before test access.
6. Report confidence intervals, per-target results, scaffold/domain coverage, failed cases, exact model/artifact hash and the negative result if one occurs.
7. Do not promote or deploy a model merely because an internal score is high. Repeat on a separate external source or prospective experimental set.

The current repository has no approved real-data snapshot and no predictive binding-affinity artifact. This protocol is an implementation gate, not evidence that such a model already exists.

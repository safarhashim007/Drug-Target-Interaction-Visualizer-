# Molevia AI — Molecular Solubility v1.0

An optional, offline research companion for the existing Drug-Target Interaction Visualizer. It uses the original ESOL-trained Random Forest artifact through the original inference function. It does **not** replace the platform's synthetic solubility endpoint, change the React application, or add a public inference service.

- Model and full release bundle: [ssaff666/molecular-solubility](https://huggingface.co/ssaff666/molecular-solubility) (access requires the owner's authorization if private).
- [Saved cross-validation results](../../validation/results/solubility_v1.cross_validation.json).
- [Licensing and attribution](LICENSE-NOTICE.md).

## Local inference (no training)

Use a separate Python 3.12 environment. Do not install these dependencies into the main Molevia environment (which uses a different scikit-learn version). Obtain the model bundle from an authorized local release copy or the Hub, using your own Hugging Face login. Keep it outside this repository, or under the ignored .solubility-v1 directory. Do not commit it.

From the GitHub checkout:

```bash
# Set BUNDLE to the complete, owner-reviewed v1.0 model release directory.
export BUNDLE="$HOME/Developer/molevia-solubility-release-draft/model"
python3.12 -m venv .solubility-v1/venv
source .solubility-v1/venv/bin/activate
python scripts/solubility_v1.py --bundle "$BUNDLE" verify
# Review features.py, predict.py, and requirements-inference.txt before installing.
python -m pip install -r "$BUNDLE/requirements-inference.txt"
python -m pip check
python scripts/solubility_v1.py --bundle "$BUNDLE" predict --trust-source --smiles 'CCO'
```

Alternatively, use the Hugging Face CLI in an environment that already has it installed:

```bash
hf auth whoami
hf download ssaff666/molecular-solubility --revision YOUR_REVIEWED_COMMIT_SHA --local-dir "$HOME/Developer/molevia-hf-model"
export BUNDLE="$HOME/Developer/molevia-hf-model"
```

Replace YOUR_REVIEWED_COMMIT_SHA with the exact revision you reviewed on the Hub. The final distribution manifest must include an artifact-hashes.json with a sha256 map for the source and inference requirements. If the local draft only has an earlier staging manifest, use the finalized release bundle instead. Run verification before execution. The fixed model and CV hashes pin the v1.0 artifacts; source checks prove consistency with the supplied manifest, **not** independent authenticity. Review the source and manifest from the trusted revision before running; the explicit trust flag permits local code execution. The isolated subprocess is not a security sandbox. Keep the original restricted skops trust list; never load an untrusted model or broaden the allowlist.

Expected JSON fields: logS (log10 mol/L), solubility_mol_L (mol/L). No confidence scores. The owner previously reported aspirin logS -1.8408 from the original Docker CLI; use this as a rounded historical smoke reference, not a new benchmark or a unit-test fixture. This integration has not been tested against the actual private model in the current workspace.

## Evaluation — saved results, not retrained

Five reported cross-validation folds. Values are unweighted fold means ± sample standard deviation, not pooled metrics or confidence intervals. The original JSON is preserved byte for byte.

| Model | RMSE (logS) ↓ | MAE (logS) ↓ | R² ↑ |
|---|---:|---:|---:|
| Baseline | 2.1819 ± 0.5283 | 1.7631 ± 0.4581 | -0.2792 ± 0.3209 |
| Random Forest | 0.8278 ± 0.0484 | 0.6301 ± 0.0486 | 0.8058 ± 0.0536 |
| Extra Trees | 0.8395 ± 0.0641 | 0.6329 ± 0.0514 | 0.8014 ± 0.0504 |
| Gradient Boosting | 0.8346 ± 0.0673 | 0.6383 ± 0.0581 | 0.8046 ± 0.0449 |

![Saved cross-validation comparison](cv-model-comparison.svg)

![Random Forest fold performance](rf-fold-performance.svg)

The upstream processed ESOL dataset contains 1,128 records. Saved test-fold counts are 315, 253, 181, 181, 181, totaling 1,111 fold records. The project reports scaffold splitting, but the aggregate artifact cannot independently verify assignments, exclusions, duplicate policy, or no leakage. The exact feature configuration, hyperparameters, and final model refit count await inspection of the original training source. The same folds informed model comparison; there is no independent final holdout or prospective validation in this evidence. No measured-vs-predicted plot or residual analysis is supported without per-compound held-out predictions. The comparison does not establish statistically significant superiority over other tree models.

## Reproducibility and tests

```bash
python -m unittest discover -s tests -p 'test_solubility_v1.py' -v
```

The tests use temporary fixture files and mocked subprocess results except for the actual saved fold data; they test artifact integrity, refusal paths, the output contract, and recomputation of summary statistics. They do not run the private trained model. The core project CI remains unchanged. The existing synthetic solubility functionality and UI are unaffected. The separate Docker Space is not part of this integration and is not deployed by this PR.

## Intended use and limitations

Educational and research exploration only, subject to the model/data terms. A SMILES-only prediction does not explicitly represent pH, temperature, salt form, physical state or experimental conditions. Not clinical, formulation, safety, regulatory or drug-efficacy advice; do not infer experimental accuracy or individual uncertainty.

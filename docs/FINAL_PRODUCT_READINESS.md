# Molevia research-beta readiness

**Release status: usable research-beta software; not a clinically, prospectively,
or externally validated drug-discovery product.**

## What is ready

Molevia provides a web interface for structure-aware compound and target
exploration, evidence/provenance display, applicability-domain checks, decision
support, and exploratory ADMET, affinity, docking and MIIS outputs. The interface
now labels outputs according to what the code actually executes:

- The affinity page does not present fallback output as a trained, calibrated pKd
  model.
- Native AutoDock Vina/GNINA scoring is not claimed unless an actual runtime
  executes it.
- ADMET artifacts and MIIS/decision outputs are marked exploratory or internal
  engineering support, not experimental proof.
- Decision output requires human review and does not auto-advance a candidate to
  assay.

## Research evidence currently available

The included real-data baseline is a frozen, research-only ExtraTrees pKi model
trained on 9,594 curated BindingDB records and evaluated on a scaffold-disjoint
held-out test set of 1,231 records. Its held-out result is MAE 0.6770, RMSE
0.8918 and Spearman rho 0.7251. See
[REAL_AFFINITY_BASELINE_REPORT.md](../validation/REAL_AFFINITY_BASELINE_REPORT.md).

On 2026-12-25 the historical curated dataset was reconstructed from the December release and the model refit using the original fixed configuration. The held-out MAE was 0.6774, RMSE 0.8927, Spearman 0.7240, and empirical interval coverage 94.23%. This is a reproduction, not independent validation. See [reproduction evidence](../validation/AFFINITY_REPRODUCTION_2026.12.25.md).

This model is intentionally not loaded by the production API/UI. Its result is
not evidence of prospective performance, docking quality, ADMET validity, or
clinical utility.

## Verification performed on 2026-08-20

| Check | Result |
| --- | --- |
| Focused real-affinity and affinity tests | 25 passed |
| Full backend suite in an offline shell | 369 passed; 3 name-resolution tests blocked only by denied external DNS |
| Re-run of those three tests with PubChem/RCSB access | 3 passed |
| Frontend production build | Passed |
| Source compile and whitespace validation | Passed |

The frontend build retains two non-blocking third-party warnings from `3dmol`:
direct `eval` in the dependency and JavaScript chunks above the size advisory.

## Local research-bundle integrity check

The r2 dataset and trained joblib artifact are not bundled in this repository.
If you possess the original, authorized files and evaluation JSON, compare their
recorded SHA-256 digests and metadata without deserializing the model:

```bash
python scripts/verify_affinity_research_bundle.py \
  --dataset data/real/affinity/processed/bindingdb_affinity_2026.08.20-r2.csv \
  --manifest data/real/affinity/processed/bindingdb_affinity_2026.08.20-r2.manifest.json \
  --artifact models/research/binding_affinity_2026.08.20-r2.joblib \
  --report models/research/binding_affinity_2026.08.20-r2.evaluation.json
```

A successful check confirms consistency with the supplied local metadata only.
It does not establish independently authenticated training lineage, scientific
validity, or runtime approval. Do not upload raw records or load unknown joblib
files. The historical internal result cannot substitute for external evaluation.

## Scientific and commercial release gates

The product must not be advertised as a validated drug-discovery predictor until
all of the following are complete:

1. Independent expert review of data curation, endpoint definition and metrics.
2. An independently curated/licensed non-overlapping external dataset, with a
   documented acquisition cutoff and a completed overlap audit.
3. External evaluation followed by a prospective experimental study relevant to
   the intended use.
4. Governance approval for runtime integration of any affinity model.
5. Licence review for any ChEMBL-derived material; the current candidate is
   CC BY-SA and has not been incorporated into the product.

## Delivery position

Molevia can now be demonstrated as an **evidence-aware computational candidate
prioritization research beta**. It should not be sold or presented as a validated
medical, clinical, assay-predictive or autonomous drug-discovery system.


## Research-beta engineering verification — 2026-12-25

PR #2 and its post-merge main run passed: 401 tests, 90.69% repository-wide
coverage (existing configuration includes tests), no pytest warnings, Bandit,
and backend/frontend Docker builds. SQLite connections now close after commit
or rollback, UTC timestamps include a timezone, and constant-input correlations
retain their neutral sentinel without emitting SciPy warnings.

The reconstructed model was reloaded locally in a separate process after digest
verification, accepted 1,172 features and returned a finite prediction. The local
check is a functional smoke test, not an independent scientific evaluation.

A hosted deployment and a complete walkthrough of every page have not been
verified. A targeted local walkthrough is recorded below. Existing deployment
credentials still require owner rotation. Dependency build warnings, including
GitHub Action Node deprecations, may remain.

## Portfolio walkthrough — 2026-12-26

GitHub was checked before editing: PRs #1–#5 were merged, and main was still
`4ba6b3b6e07194ef5d0adc5ed66e33858a8a3895`. Its [post-merge workflow](https://github.com/safarhashim007/Drug-Target-Interaction-Visualizer-/actions/runs/51793181744)
completed successfully. Job logs confirmed **410 passed**, **90.71% coverage**
with the existing **90% gate**, Bandit, and both Docker builds. These are
commit-specific CI results, not newly rerun local backend tests.

The agent operated the actual Brave app on the owner's Mac at localhost:3000,
not a cloud browser's localhost. The running process's source revision was not
independently attested. Only the targeted behaviors below were exercised.

| Check | Observed result in this session |
| --- | --- |
| Aspirin SMILES + COX2 | Success banner; aspirin MW 180.16, LogP 1.31, QED 0.55; MIIS 59.7 and displayed confidence 57%. These scores are heuristic. |
| Aspirin + ethanol comparison | Added Ethanol / CCO; scores 59.7 and 58.7, drug-likeness components 89 and 83; both rows displayed “Not evaluated” for affinity, docking and ADMET. |
| Corrected scientific report | Generated aspirin/COX2 report; MW 180.16, LogP 1.31, TPSA 63.6, HBD 1, HBA 3, rotatable bonds 2, Lipinski violations 0; explicit methods and no measured binding/safety conclusion. CID displayed “Not supplied.” |
| PDF export | Actual exported file inspected: one A4 page (594.96 × 841.92 pt), expected descriptors and limitations, no local URL/path header; browser headers/footers disabled. [Sample PDF](examples/aspirin-cox2-research-report.pdf). |
| Aspirin CSV export | Saved and parsed: aspirin, COX2, supplied SMILES and all six descriptor values matched the report. |
| Screenshots | Three real page captures saved under `docs/images/`, visually inspected and cropped to app panels; profile header, tabs, chat and debugger panels excluded. Native screenshot API returned grey frames, so Brave's page-only capture was used. |
| Video | Pending. No screen-video recording method is exposed by the available computer API. [Recording script](DEMO_GUIDE.md#recording-script--video-pending) provided; no footage claimed. |
| Local frontend build | `npm run build` passed on Node 26.8.2, including all three report regression tests, TypeScript and Vite; existing 3dmol eval/chunk-size warnings remain. |
| Documentation assets | Local Markdown links/image paths resolved, all three PNGs decoded, sample PDF page count and text checked, and `git diff --check` passed. |

The initial compound-name analysis attempt did not finish before the page was
refreshed. The successful analysis and captures used the explicit aspirin
SMILES. This session does not establish reliability of name resolution.

Invalid-input clearing, ethanol CSV/Markdown/JSON content and the earlier aspirin
PDF layout checks were reported completed by the owner before this session.
They were not repeated here. No full-page acceptance, external scientific
validation or hosted deployment result is inferred from those checks.

### Remaining presentation and hosting limits

Legacy dashboard evidence-rationale, molecular-insight and copilot panels still
contain unsupported statements about confirmed interaction, binding poses,
residue contacts and toxicity. The corrected report does not establish these.
The selected screenshots do not certify all dashboard wording. MIIS gate and
qualification labels are internal engineering rules, not experimental evidence.

The separate BindingDB ExtraTrees pKi baseline remains outside the runtime.
Reproduced held-out MAE 0.6774, RMSE 0.8927, Spearman 0.7240 and empirical
interval coverage 94.23% remain reproduction results, not independent external
validation. No binding, toxicity, safety, clinical utility or native docking
execution was demonstrated by this walkthrough.

See the [Render deployment assessment](DEPLOYMENT_READINESS.md) for concrete
access, persistence, dependency and hosting gates. No paid resources, account
agreements, credentials, permissions or public development-server exposure were
changed as part of the portfolio work.

## Deployment hardening follow-up

Server-side authorization and CSRF protections now cover the API; the frontend
checks the server session. Explicit origins replace broad passkey-domain exceptions.
The disposable Render demo disables passkeys, labels storage limits and uses
SQLite project storage with a single threaded application worker. No persistent
research-data guarantee is made. Dashboard scientific overclaims and fabricated
placeholder scores were removed. The fresh npm audit reports zero vulnerabilities.

The agent completed the updated local browser workflow and saved an aspirin PDF
while the owner started native screen recording. The recording has not yet been
received or inspected, so video remains pending. See the deployment assessment
for the distinction between local verification and hosted readiness.

### Reviewed demo recording

The saved native Mac recording was inspected and edited into an approximately
81-second silent clip at `docs/demo/molevia-research-demo.mp4`. Setup/debugger
footage and save dialogs were cut. Audio was removed. The clip shows actual
aspirin analysis, ethanol comparison and report generation, followed by the
exported report view. This is an edited local walkthrough, not hosted validation.

## Hosted verification — 2026-12-27

The existing Render service in the owner-selected workspace was verified on the
**free** plan. PR #7 merged as `5620c864ce584927e766582737c6d70fc6bb99f0`.
Render deployment `dep-dcoe5unb9u1s73eu5i9g` reached `live` for that exact commit.
Live URL: https://drug-target-visualizer.onrender.com

Fresh username/password and signing-key values were generated securely and
provisioned through Render without displaying them or committing them. Existing
environment settings were preserved. No paid resources or account agreements
were created. Credential values remain in the owner's Render environment settings.

Hosted checks passed: HTTPS health; anonymous API rejection; disposable-demo
flags; disabled passkeys; fresh-credential login; aspirin/COX2 descriptor analysis;
aspirin/ethanol comparison with separate descriptor-derived scores; SPA routes
`/` and `/reports`; missing-CSRF rejection; logout; and API rejection after logout.

This was an automated hosted API/route smoke test. The PDF layout and recorded
browser workflow were verified locally; an end-to-end hosted browser/PDF test,
load test, cold-start timing and restart-persistence test were not performed.
Free-host storage remains disposable, and no scientific validation is implied.
The earlier pending-deployment entries above are historical pre-deployment records.

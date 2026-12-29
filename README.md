# Molevia AI

Evidence-aware molecular exploration and prioritization for research.

**[Live research-beta demo](https://drug-target-visualizer.onrender.com)** — sign-in required.
Credentials are managed privately in Render; they are never published here.
The free service can sleep when idle and its demo storage is disposable.

[![CI](https://github.com/safarhashim007/Drug-Target-Interaction-Visualizer-/actions/workflows/ci.yml/badge.svg)](https://github.com/safarhashim007/Drug-Target-Interaction-Visualizer-/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Research beta.** Explore molecular structures, descriptors, public-source evidence,
and explicitly labelled screening rules in one workspace. The real-data affinity
baseline is reproducible as a separate research artifact. Production integration
requires scientific review and external validation.

## What you can demonstrate

- Analyze a SMILES structure with RDKit physicochemical descriptors and structural alerts.
- Inspect compound and target context from PubChem and RCSB, with source limitations.
- Explore 3D molecular conformers and receptor context.
- Compare candidates, organize research projects, and export reports.
- Review exploratory ADMET, affinity and composite prioritization signals with method labels.

Native Vina/GNINA execution is not bundled. BBB and solubility artifacts use
synthetic rule-labelled training data. Displayed screening confidence is not
calibrated assay evidence. See [readiness and limits](docs/FINAL_PRODUCT_READINESS.md).

## Molecular Solubility v1.0 — separate ESOL research module

The opt-in ESOL-trained Random Forest release predicts aqueous logS from SMILES.
See [local inference, saved evaluation and reproducibility](docs/solubility-v1/README.md),
[licensing and attribution](docs/solubility-v1/LICENSE-NOTICE.md), and the
[Hugging Face model](https://huggingface.co/ssaff666/molecular-solubility) (authorized access if private).
This does not replace the current synthetic ADMET solubility path; trained weights
and raw datasets are not included in GitHub. No Space is deployed by this integration.

## See the research workspace

Real app captures from the existing local Brave session on **2026-12-26**.
Images contain cropped app content only. These demonstrate software behavior;
they do not validate the scientific outputs.

![Aspirin SMILES analyzed with COX2 context, showing MIIS 59.7 and inferred or unevaluated evidence components](docs/images/aspirin-cox2-analysis.png)

*Aspirin / COX2 analysis. MIIS 59.7 and the displayed 57% confidence are
heuristics. “Gate: Passed” and “Qualified” are internal rule labels; the affinity,
docking and ADMET baseline numbers are not measured evidence or safety findings.*

![Candidate comparison for COX2 showing aspirin at 59.7 and ethanol CCO at 58.7, with affinity, docking and ADMET marked Not evaluated](docs/images/aspirin-ethanol-comparison.png)

*Aspirin and ethanol receive separate descriptor-derived scores. The comparison
explicitly marks missing evidence “Not evaluated.” Rank does not establish potency.*

![Corrected aspirin research report with COX2 context, calculated descriptors, PDF export and explicit methods and scientific limitations](docs/images/aspirin-research-report.png)

*The corrected report records calculated properties and unverified endpoints.
Download the [actual one-page A4 PDF exported in the walkthrough](docs/examples/aspirin-cox2-research-report.pdf).*

Follow the [demo guide and recording script](docs/DEMO_GUIDE.md).
[Watch the real, silent research demo](docs/demo/molevia-research-demo.mp4).
The owner started native Mac recording; the agent operated the app. The edited
clip excludes setup/debugger footage and save dialogs, and includes the exported
report view. It contains no audio.

## Research evidence

One fixed ExtraTrees configuration predicts **pKi** from ligand and protein-sequence
features using BindingDB literature-curated human single-chain exact Ki records.
Global Bemis–Murcko scaffold splitting keeps train, validation and test scaffolds separate.

| Reproduction, 2026-12-25 | Result |
| --- | ---: |
| Train / validation / test records | 9,594 / 1,155 / 1,231 |
| Held-out MAE | 0.6774 pKi |
| Held-out RMSE | 0.8927 pKi |
| Held-out Spearman | 0.7240 |
| Empirical interval coverage, nominal 90% | 94.23% |

This reproduces the historical internal experiment; it is not an independent
external evaluation. See the [reproduction record](validation/AFFINITY_REPRODUCTION_2026.12.25.md),
[original report](validation/REAL_AFFINITY_BASELINE_REPORT.md), and
[dataset protocol](data/real/affinity/DATASET_PROTOCOL.md).
Raw records and trained research artifacts are kept outside Git.

## Run locally

Use Python 3.13 (the CI/Docker version), Node.js 22.12+ and npm.

```bash
git clone https://github.com/safarhashim007/Drug-Target-Interaction-Visualizer-.git
cd Drug-Target-Interaction-Visualizer-
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
cp .env.example .env
```

Edit `.env` with a unique `AUTH_DEMO_USERNAME`, an `AUTH_DEMO_PASSWORD` of at least
12 characters, and a fresh `SECRET_KEY` of at least 32 characters.
Generate a key locally with `python -c "import secrets; print(secrets.token_hex(32))"`.
Never commit these values. Rotate previously exposed passwords and signing keys
in existing deployments; a code update cannot perform that rotation for you.

Load the environment and start Flask:

```bash
set -a
source .env
set +a
python app.py
```

In a second terminal:

```bash
cd frontend
npm ci
npm run dev
```

Open **http://localhost:3000**. The frontend proxies API requests to Flask on
port **5001**. PubChem/RCSB lookups require internet access; Redis has an in-memory
fallback. Passkeys require a compatible authenticator and correct origin settings.

Container deployments use secure session cookies and require an HTTPS origin
configured through `PUBLIC_BASE_URL` (Render supplies `RENDER_EXTERNAL_URL`).
The development instructions above support local HTTP. Targeted hosted smoke checks passed for commit `5620c86`; see the
[deployment verification record](docs/DEPLOYMENT_READINESS.md#hosted-verification--2026-12-27).

## Five-minute demo

1. Sign in using the credentials you configured.
2. Analyze aspirin using SMILES `CC(=O)OC1=CC=CC=C1C(=O)O`.
3. Inspect descriptors, structure and the labels on exploratory screening outputs.
4. Compare with ethanol, `CCO`, and inspect the research workspace.
5. Export a report and explain the difference between rule-based output and the
   separate BindingDB experiment.

The [demo guide](docs/DEMO_GUIDE.md) records the targeted browser walkthrough,
expected values, export steps and remaining limitations. A complete end-to-end
acceptance test of every page has not been performed.

## Verify the software

```bash
pytest --cov=. --cov-report=term-missing --cov-fail-under=90
bandit -r ai/ api/ services/ -x tests/
cd frontend
npm ci
npm run build
```

Install Bandit separately with `pip install bandit` if needed.
The [post-merge CI run for main at `4ba6b3b`](https://github.com/safarhashim007/Drug-Target-Interaction-Visualizer-/actions/runs/51793181744)
was rechecked on 2026-12-26: **410 backend tests**, **90.71% coverage**, Bandit,
and both Docker builds passed. This is a commit-specific record; the workflow
badge links to current results. Coverage follows the existing repository-wide
configuration, which includes test files. The **90% coverage gate is preserved**.
Third-party build warnings and dependency advisories remain; see the
[Render deployment assessment](docs/DEPLOYMENT_READINESS.md).

## Reproduce the research

Follow [the reproduction record](validation/AFFINITY_REPRODUCTION_2026.12.25.md)
for the exact archive, hashes, environment and fixed training configuration.
Use [the bundle verifier](scripts/verify_affinity_research_bundle.py) before
loading a locally obtained research artifact. Verification checks consistency
with recorded metadata; it does not establish scientific validity.

## Architecture

React 19 + TypeScript → Flask REST API → RDKit analysis and public-source services.
Redis caching, Prometheus metrics and OpenTelemetry support service operation.
SQLite stores passkey credentials. Research curation, training and validation are
separate scripts with versioned manifests and recorded data provenance.

## License and scope

Code: [MIT](LICENSE). BindingDB-curated data requires attribution under its own
terms; imported sources can have different licenses. See the dataset protocol.

Molevia is for computational research and education. Outputs require expert
interpretation and experimental validation before scientific or clinical use.

## API access and disposable demo storage

Both API prefixes require a verified server session for research data. Bootstrap
CSRF with `GET /api/v1/auth/session`, sign in through `/auth/login`, and send the
returned token as `X-CSRF-Token` on subsequent mutations. Health and version are
public. Login is limited to five attempts per minute across both prefixes.

Render demo mode disables passkeys and clearly labels project storage as
disposable. SQLite provides consistency on one filesystem, not durable storage
on Render Free. Use public demonstration molecules only.

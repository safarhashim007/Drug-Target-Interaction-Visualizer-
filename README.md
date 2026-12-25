# Molevia AI

Evidence-aware molecular exploration and prioritization for research.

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

Alternatively, populate `.env` then run `docker compose up --build` and open
**http://localhost**. A public hosted deployment has not been verified.

## Five-minute demo

1. Sign in using the credentials you configured.
2. Analyze aspirin using SMILES `CC(=O)OC1=CC=CC=C1C(=O)O`.
3. Inspect descriptors, structure and the labels on exploratory screening outputs.
4. Compare with ethanol, `CCO`, and inspect the research workspace.
5. Export a report and explain the difference between rule-based output and the
   separate BindingDB experiment.

These are demonstration inputs; this walkthrough is not a recorded browser acceptance test.

## Verify the software

```bash
pytest --cov=. --cov-report=term-missing --cov-fail-under=90
bandit -r ai/ api/ services/ -x tests/
cd frontend
npm ci
npm run build
```

Install Bandit separately with `pip install bandit` if needed.
The reliability/evidence PR passed **401 tests**, **90.69% coverage**, no pytest
warnings, Bandit, and backend/frontend Docker builds. The workflow badge links to
current results. Coverage follows the existing repository-wide configuration,
which includes test files. Third-party build warnings can still occur.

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

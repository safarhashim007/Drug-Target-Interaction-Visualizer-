# Render deployment readiness — 2026-12-26

**Assessment: suitable for preparing a disposable research-beta demo;
public deployment is not verified or cleared by this review.** No Render
resources, account agreements, credentials or access policies were changed.
No local development server was exposed.

This assessment follows the current Dockerfile, Blueprint and application
configuration. Older deployment guides contain placeholder clone URLs, older
runtime versions, environment-variable names and model-loading examples; use
the current README and configuration as the authority for this research beta.

## Existing configuration

The starting point is [`render.yaml`](../render.yaml): one Docker web service,
`plan: free`, root `Dockerfile`, health path `/api/v1/health`, production mode,
debug off, generated `SECRET_KEY`, and externally supplied demo credentials.
The root Dockerfile builds the React frontend into the Flask image and serves
the SPA and API together through Gunicorn on `0.0.0.0:5000`. The Blueprint's
`PORT=5000` agrees with that fixed binding. No second frontend service is required
for this configuration.

The current Blueprint reference calls the runtime field `runtime`; the existing
`env: docker` spelling is deprecated. This review did not sync or migrate a live
Blueprint. See [Render's Blueprint reference](https://render.com/docs/blueprint-spec).

## Verified and remaining gates

| Area | Evidence or action still needed |
| --- | --- |
| Build | Main `4ba6b3b` passed Bandit, 410 backend tests, 90.71% coverage and both Docker builds in [CI run 51793181744](https://github.com/safarhashim007/Drug-Target-Interaction-Visualizer-/actions/runs/51793181744). New PR CI must pass before merge. |
| Frontend | Local `npm run build` passed on Node 26.8.2: three report regression tests, TypeScript and Vite. The existing 3dmol eval and chunk-size warnings remain. Both Dockerfiles still use Node 20 while the README specifies Node 22.12+; align the build environment in a separate deployment change. |
| Secrets | Owner must provide fresh `AUTH_DEMO_USERNAME`, password ≥12 characters, and a random signing key ≥32 characters. Previously exposed deployment credentials require owner rotation. Values were not read, committed or changed in this review. |
| Public access | Analysis, prioritization and project routes lack the session guard used by passkey management. The frontend login is not a general API authorization boundary. Decide the intended public-demo access model and implement/review it before launch; this PR does not alter access. |
| Origin configuration | Default WebAuthn RP/origins point to localhost and CORS defaults to `*`. Set the intended HTTPS origin/RP and review CORS before hosting. These access-sensitive settings were not changed. |
| Persistence | Passkeys use local SQLite; project storage and rate limiting are process-local. Four Gunicorn workers do not provide shared durable project state. Free Render storage cannot preserve SQLite across restarts/redeploys/spin-down. A storage design is still needed for persistent use. |
| Dependencies | `npm ci --ignore-scripts` and `npm audit --json` reported 8 affected dependency entries (1 moderate, 6 high, 1 critical). The critical entry is the development tool Vite; direct runtime Axios is high and react-router-dom is moderate. Other affected entries are es-toolkit, follow-redirects, nanoid, react-router and source-map-js. Review applicability, upgrade deliberately and rerun checks before public deployment. Audit severity is not an exploitability test of the deployed app. |
| Capacity | No Render cold-start, memory, concurrent-request or outbound PubChem/RCSB smoke test was performed. Four RDKit/scikit-learn workers need measurement against the selected plan. |
| Scientific presentation | Corrected report and comparison labels were observed. Legacy dashboard rationale/insight/copilot panels still overstate binding, docking and safety evidence; review before public presentation. |
| Hosted smoke test | No Render service URL, dashboard state, TLS, login, SPA deep-link, health check, analysis or export has been verified on hosted infrastructure. |

Render documents that free services idle after 15 minutes, have ephemeral local
files and cannot attach persistent disks. A free plan is a demo constraint, not
a persistent production deployment. Usage allowances and any workspace billing
or spend limits must be checked before creating resources. See
[Render's free-service limits](https://render.com/docs/free).

## Next deployment review

After the access, dependency, presentation and storage gates are addressed,
review the existing Blueprint in the owner's Render account. Keep `plan: free`
unless the owner explicitly approves another plan. Stop before paid resources,
account agreements, credential provisioning/rotation or security-sensitive access
changes. Do not tunnel or forward the Mac's development ports to the internet.

For an authorized hosted deployment, record the deployed commit and URL, then
check HTTPS, `/api/v1/health`, the SPA root and `/reports` deep link, configured
login, aspirin/COX2 analysis, ethanol comparison and PDF/CSV/Markdown/JSON export.
Document cold-start behavior, resource use and restart persistence separately.
Do not mark these checks passed based on local screenshots or image-build success.

## Deployment-hardening update

The hardening branch adds server-session checks to both API prefixes, CSRF tokens
for mutations, explicit production HTTPS origins, shared login throttling and
server-verified frontend sessions. WebAuthn origins are explicitly configured;
broad hosting-domain exceptions are removed. Render demo mode disables passkeys.

Projects now use an app-owned SQLite store, shared by processes on the same
filesystem. Render Free remains disposable: projects can disappear on restart or
redeploy. The app displays that limit. No persistent disk or database is provisioned.
The container uses one threaded worker and Node 22 build stages.

Dependency updates within declared ranges reported zero npm vulnerabilities.
Fabricated dashboard scores, residue contacts, absorption/toxicity conclusions
and evidence rationale were replaced with calculated or unevaluated labels.
The BindingDB model remains separate; scientific validation has not changed.

A native user-started recording was used while the agent performed aspirin,
ethanol comparison, report generation and PDF export. Video publication remains
pending receipt and inspection of the saved file. The attempted automatic recorder
was blocked by a browser security warning and native recorder timeout; neither
was bypassed. No recording is claimed as reviewed yet.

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

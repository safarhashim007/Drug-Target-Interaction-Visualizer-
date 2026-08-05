# Enterprise Deployment & DevOps Guide (Version 4.3)

## Overview
Version 4.3 adds production-grade containerization, Kubernetes topologies, GitHub Actions CI/CD workflows, and Nginx reverse proxies.

---

## 1. Local Production Stack (`docker-compose`)

Build and launch the complete stack locally using Docker Compose:

```bash
docker-compose up --build -d
```

### Services Orchestrated:
- **`backend`**: Flask Gunicorn WSGI server listening on port `5000`. Includes automated `curl` healthcheck probe (`/api/v1/health`).
- **`frontend`**: React Vite Single Page App served via Nginx on port `80`.
- **`redis`**: Redis 7.0 in-memory database for API result caching.

---

## 2. Kubernetes Cluster Deployment (`deploy/k8s/`)

Deploy to any CNCF-compliant Kubernetes cluster (GKE, EKS, AKS, minikube):

```bash
kubectl apply -f deploy/k8s/backend.yaml
```

### Topologies Implemented:
- **`Deployment`**: 3-replica rolling deployment strategy.
- **`Service`**: ClusterIP internal load balancer mapping port `5000`.
- **`Probes`**: Liveness (`/api/v1/health` delay 15s) and Readiness probes (`/api/v1/health` delay 5s).
- **`Resource Limits`**: Requests: 250m CPU / 256Mi RAM; Limits: 1000m CPU / 1Gi RAM.

---

## 3. GitHub Actions CI/CD Pipeline (`.github/workflows/ci.yml`)

The automated workflow triggers on push or pull requests to `main`:
1. **Lint & Security Audit**: Runs Bandit static security analyzer against `ai/`, `api/`, and `services/`.
2. **Unit & Integration Test Gate**: Runs `pytest` with code coverage verification (`--cov-fail-under=90`).
3. **Docker Container Builds**: Compiles multi-stage production images for backend and frontend.

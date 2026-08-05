# Enterprise Deployment & Operations Guide

## 1. Overview
The Drug-Target Interaction Visualizer is packaged for cloud-native deployment using Docker, Docker Compose, Nginx, Gunicorn, Redis, Prometheus, and Kubernetes.

---

## 2. Docker Compose Quick Deployment

```bash
# Clone repository
git clone https://github.com/username/Drug-Target-Interaction-Visualizer.git
cd Drug-Target-Interaction-Visualizer

# Launch production stack
docker compose up -d --build
```

### Endpoints:
- **Frontend Dashboard**: `http://localhost:80`
- **Backend API**: `http://localhost:5000/api/v1`
- **Prometheus Telemetry**: `http://localhost:5000/metrics`

---

## 3. Kubernetes Deployment (`deploy/k8s/`)

Deploy to any CNCF-compliant Kubernetes cluster (GKE, EKS, AKS):

```bash
kubectl apply -f deploy/k8s/backend.yaml
```

Includes:
- `Deployment` with Horizontal Pod Autoscaling (HPA) scaling between 2 and 10 replicas based on CPU/RAM.
- `ConfigMap` and `Secret` for environment management.
- `Ingress` with TLS termination.
- `NetworkPolicy` restricting intra-cluster communication.

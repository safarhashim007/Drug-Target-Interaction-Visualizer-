# Deployment Guide
# Drug-Target Interaction Visualizer
## Version 4.0

**Document Version:** 1.0
**Status:** Active
**Last Updated:** August 2026

---

## 1. Prerequisites

| Requirement | Version | Notes |
|-------------|---------|-------|
| Python | 3.11+ | Required |
| Docker | 24.x+ | For containerized deployment |
| Docker Compose | 2.x+ | For local development |
| Redis | 7.x | Optional (in-memory fallback available) |
| Git | 2.x+ | For development |

---

## 2. Quick Start (Local Development)

### 2.1 Clone and Setup

```bash
git clone https://github.com/your-org/drug-target-interaction-visualizer.git
cd drug-target-interaction-visualizer

# Create virtual environment
python -m venv venv
source venv/bin/activate      # macOS/Linux
venv\Scripts\activate         # Windows

# Install dependencies
pip install -r requirements.txt
```

### 2.2 Configure Environment

```bash
cp .env.example .env
# Edit .env as needed
```

**Key environment variables:**

```bash
FLASK_ENV=development
SECRET_KEY=your-secret-key-here
REDIS_URL=redis://localhost:6379/0
CACHE_TTL=3600
LOG_LEVEL=INFO
GUNICORN_WORKERS=4
```

### 2.3 Run Development Server

```bash
# Flask development server (no Gunicorn)
flask run --port 5000

# Or with Gunicorn
gunicorn --config gunicorn.conf.py "app:create_app()"
```

### 2.4 Verify Installation

```bash
# Health check
curl http://localhost:5000/api/v1/health

# Quick molecular analysis
curl -X POST http://localhost:5000/api/v1/analyze \
  -H "Content-Type: application/json" \
  -d '{"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"}'

# Interactive API docs
open http://localhost:5000/docs/

# Prometheus metrics
open http://localhost:5000/metrics
```

---

## 3. Docker Deployment

### 3.1 Build and Run

```bash
# Build image
docker build -t dtiv:latest .

# Run container
docker run -p 5000:5000 \
  -e SECRET_KEY=your-secret-key \
  -e FLASK_ENV=production \
  dtiv:latest
```

### 3.2 Docker Compose (Recommended)

```bash
# Start all services (Flask + Redis)
docker-compose up --build

# Run in background
docker-compose up -d --build

# View logs
docker-compose logs -f web

# Stop services
docker-compose down
```

**`docker-compose.yml` services:**

| Service | Port | Description |
|---------|------|-------------|
| `web` | 5000 | Flask application (Gunicorn) |
| `redis` | 6379 | Redis cache (optional) |

### 3.3 Health Check

The container includes a built-in health check:

```bash
docker inspect --format='{{.State.Health.Status}}' dtiv-container
```

---

## 4. Production Deployment

### 4.1 Recommended Stack

```
Internet
    │
    ▼
Nginx (TLS termination, static file serving)
    │
    ▼
Gunicorn (4–8 gthread workers)
    │
    ├──▶ Redis 7.x (cache)
    ├──▶ Prometheus (metrics scrape)
    └──▶ models/ directory (model artifacts)
```

### 4.2 Gunicorn Configuration (`gunicorn.conf.py`)

```python
bind = "0.0.0.0:5000"
workers = (2 * multiprocessing.cpu_count()) + 1
worker_class = "gthread"
threads = 4
timeout = 120
keepalive = 5
max_requests = 1000
max_requests_jitter = 100    # Prevents thundering herd
graceful_timeout = 30
preload_app = True
```

### 4.3 Nginx Configuration

```nginx
server {
    listen 80;
    server_name your-domain.com;
    return 301 https://$host$request_uri;
}

server {
    listen 443 ssl;
    server_name your-domain.com;

    ssl_certificate     /etc/ssl/certs/cert.pem;
    ssl_certificate_key /etc/ssl/private/key.pem;

    location / {
        proxy_pass http://127.0.0.1:5000;
        proxy_set_header Host $host;
        proxy_set_header X-Real-IP $remote_addr;
        proxy_set_header X-Forwarded-For $proxy_add_x_forwarded_for;
        proxy_set_header X-Forwarded-Proto $scheme;
        proxy_read_timeout 120;
        proxy_connect_timeout 30;
    }

    location /metrics {
        # Restrict to internal Prometheus scraper
        allow 127.0.0.1;
        deny all;
        proxy_pass http://127.0.0.1:5000/metrics;
    }
}
```

### 4.4 Production Environment Variables

```bash
FLASK_ENV=production
SECRET_KEY=<strong-random-256-bit-key>
REDIS_URL=redis://:password@redis-host:6379/0
CACHE_TTL=3600
LOG_LEVEL=WARNING
CORS_ORIGINS=https://your-domain.com
RATE_LIMIT=200 per minute
OTEL_EXPORTER_OTLP_ENDPOINT=http://otel-collector:4317
```

---

## 5. ML Model Deployment

### 5.1 Adding Models

Place trained model files in the `models/` directory before starting the application:

```bash
# Copy trained model artifacts
cp /path/to/solubility.joblib models/
cp /path/to/bbbp_classifier.joblib models/
cp /path/to/binding_affinity.onnx models/

# Restart application to load new models
docker-compose restart web
```

### 5.2 Model Verification

```bash
# Check model is loaded correctly
curl -X POST http://localhost:5000/api/v1/predict-admet \
  -H "Content-Type: application/json" \
  -d '{"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"}' | \
  jq '.admet.solubility.model_type'
# Should return: "esol_formula" or "rf_trained" depending on model presence
```

---

## 6. Monitoring

### 6.1 Prometheus

Metrics are exposed at `GET /metrics`. Add a Prometheus scrape config:

```yaml
# prometheus.yml
scrape_configs:
  - job_name: "dtiv"
    static_configs:
      - targets: ["localhost:5000"]
    metrics_path: "/metrics"
    scrape_interval: 15s
```

### 6.2 Key Metrics to Monitor

| Metric | Alert Threshold | Description |
|--------|----------------|-------------|
| `dtv_http_request_duration_seconds{p95}` | > 5s | Slow API responses |
| `dtv_cache_hit_ratio` | < 0.5 | Low cache efficiency |
| `dtv_http_requests_total{status_code="500"}` | > 0 | Internal errors |
| `dtv_simulation_duration_seconds{p95}` | > 60s | Slow simulations |

### 6.3 Structured Logging

Logs are emitted in structured format with key-value pairs:

```
INFO: Molecular intelligence analysis complete smiles_len=24 top_sim=Ibuprofen
INFO: Drug repurposing analysis complete drug=Aspirin top_candidate=Colorectal Cancer
```

Configure log aggregation (e.g., Loki, ELK, CloudWatch) to parse structured log entries.

---

## 7. Testing in Deployment

### 7.1 Smoke Tests

```bash
# Run the full test suite
pytest tests/ -v --tb=short

# Run specific test file
pytest tests/test_routes.py -v

# Run with coverage report
pytest --cov=. --cov-report=term-missing

# Check code quality
ruff check .
black --check .
mypy . --ignore-missing-imports
```

### 7.2 Load Testing

```bash
# Install locust
pip install locust

# Run load test (requires locustfile.py)
locust --headless -u 20 -r 2 --run-time 60s --host http://localhost:5000
```

---

## 8. Troubleshooting

### Redis Connection Failed

```
WARN: Redis unavailable, falling back to in-memory cache
```

**Resolution:** Application continues with degraded caching. Redis is optional. Start Redis:

```bash
docker run -d -p 6379:6379 redis:7-alpine
```

### SMILES Parse Error

```json
{"error": "ValidationError", "message": "Invalid SMILES string", "status_code": 422}
```

**Resolution:** Validate SMILES at https://www.cheminfo.org/ before sending.

### Rate Limit Exceeded

```json
{"error": "RateLimitExceeded", "message": "200 per 1 minute", "status_code": 429}
```

**Resolution:** Increase `RATE_LIMIT` environment variable or implement client-side request throttling.

### Gunicorn Worker Timeout

```
[CRITICAL] WORKER TIMEOUT (pid:12345)
```

**Resolution:** Long-running operations (MD simulation, large screening panels) may exceed the default 30s Gunicorn timeout. Increase `timeout` in `gunicorn.conf.py` or move operations to Celery async workers.

---

## 9. Upgrading

```bash
# Pull latest changes
git pull origin main

# Update dependencies
pip install -r requirements.txt --upgrade

# Run tests to verify
pytest tests/ -v

# Rebuild Docker image
docker-compose build --no-cache

# Rolling restart (zero-downtime with Nginx upstream)
docker-compose up -d --build web
```

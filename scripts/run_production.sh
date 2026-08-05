#!/usr/bin/env bash
set -e

echo "Starting Drug-Target Interaction Visualizer in Production mode (Gunicorn)..."
export APP_ENV=production
export HOST=${HOST:-"0.0.0.0"}
export PORT=${PORT:-"5000"}

gunicorn -c gunicorn.conf.py app:app

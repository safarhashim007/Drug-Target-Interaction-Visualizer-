#!/usr/bin/env bash
set -e

echo "Starting Drug-Target Interaction Visualizer in Development mode..."
export APP_ENV=development
export HOST=${HOST:-"0.0.0.0"}
export PORT=${PORT:-"5001"}
export DEBUG=true

python3 app.py

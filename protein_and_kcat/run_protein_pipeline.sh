#!/bin/bash
# Run protein retrieval on a login/compute node with real internet (not Cursor sandbox).
# Usage:
#   bash run_protein_pipeline.sh
set -euo pipefail
DIR="$(cd "$(dirname "$0")" && pwd)"
PY="${PY:-/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gpy/bin/python}"
cd "$DIR"
mkdir -p output
# Clear Cursor sandbox proxies if present
unset HTTP_PROXY HTTPS_PROXY http_proxy https_proxy ALL_PROXY all_proxy SOCKS_PROXY SOCKS5_PROXY || true
echo "Running: $PY -u run_protein_pipeline.py"
exec "$PY" -u run_protein_pipeline.py 2>&1 | tee output/pipeline_run_login.log

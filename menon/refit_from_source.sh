#!/usr/bin/env bash
# Explicit opt-in to fetch public IGVF data in an isolated, writable copy.
set -euo pipefail
cd "$(dirname "$0")/analysis"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python pd_paired.py
python -u grab.py >grab.log 2>&1 &
download_pid=$!
trap 'kill "$download_pid" 2>/dev/null || true' EXIT
until [ -f feature_order.txt ] || compgen -G 'raw/*.tar.gz' >/dev/null; do
  if ! kill -0 "$download_pid" 2>/dev/null; then echo "See analysis/grab.log"; exit 1; fi
  sleep 2
done
python -u process.py
wait "$download_pid"
trap - EXIT
python process.py
python pseudobulk.py
python refit_s3.py "$@"
python ../reviewPD/cell_composition.py

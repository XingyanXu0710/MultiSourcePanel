#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
config="${1:-configs/test.R}"
output="${2:-runs/test}"
workers="${3:-40}"
mkdir -p "$output"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
nohup Rscript --vanilla run_simulation.R run --config "$config" --output "$output" --workers "$workers" > "$output/run.txt" 2>&1 < /dev/null &
printf 'Started PID %s; log: %s/run.txt\n' "$!" "$output"

#!/bin/bash
# Root-node filter, one array task per MIPLIB instance. Usually submitted by submit_filter.sh.
# By hand, from the repo root, with a new RUN_ID for each run:
#   sbatch -p <partition> [-C <constraint>] --array=1-<number of instances> --export=ALL,RUN_ID=1 scripts/instance_filter/filter_array.sh

#SBATCH --job-name=fpfw-filter
#SBATCH --time=00:25:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

set -euo pipefail

# -------- 1. environment --------
cd "$SLURM_SUBMIT_DIR"
if [ -n "${JULIA_BIN:-}" ]; then
    export PATH="$JULIA_BIN:$PATH"
fi

INSTANCE_DIR="${INSTANCE_DIR:-../instances/miplib_full}"
OUT_DIR="misc/filter_tasks${RUN_ID:+_run$RUN_ID}"
ROOT_TIME_LIMIT=300.0

# -------- 2. redirect logs --------
mkdir -p misc/slurm_logs "$OUT_DIR"
log="misc/slurm_logs/filter_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
exec > "$log.out" 2> "$log.err"
if [ ! -f scripts/instance_filter/filter_instances.jl ]; then
    echo "Error: submit from the repo root" >&2
    exit 1
fi

# -------- 3. run --------
julia --project scripts/instance_filter/filter_instances.jl "$INSTANCE_DIR" "$OUT_DIR" "$ROOT_TIME_LIMIT" task "$SLURM_ARRAY_TASK_ID"

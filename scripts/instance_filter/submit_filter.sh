#!/bin/bash
# Submit several filter runs, then compare them once all have finished.
# Output: <outDir>/run<k>.csv and <outDir>/aggregated.csv, with <outDir> relative to the repo root.
# Usage: bash scripts/instance_filter/submit_filter.sh [-d] [-n runs] <outDir>
#   -d   dry run, only print the sbatch commands
#   -n   number of runs, default 3

set -euo pipefail

DRY_RUN=0
N_RUNS=3
while getopts "dn:" opt; do
    case "$opt" in
        d) DRY_RUN=1 ;;
        n) N_RUNS="$OPTARG" ;;
        *) exit 1 ;;
    esac
done
shift $((OPTIND - 1))
[ $# -eq 1 ] || { echo "Usage: bash scripts/instance_filter/submit_filter.sh [-d] [-n runs] <outDir>" >&2; exit 1; }
OUT_DIR="$1"
case "$N_RUNS" in ''|*[!0-9]*) echo "Error: -n must be a number, got '$N_RUNS'" >&2; exit 1 ;; esac
[ "$N_RUNS" -ge 2 ] || { echo "Error: -n must be at least 2 to compare runs" >&2; exit 1; }

FPFW_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$FPFW_DIR"
source scripts/cluster.env
export INSTANCE_DIR="${INSTANCE_DIR:-../instances/miplib_full}"
shopt -s nullglob
files=("$INSTANCE_DIR"/*.{mps,lp}{,.gz})
nInstances=${#files[@]}
[ "$nInstances" -gt 0 ] || { echo "Error: no instances found in $INSTANCE_DIR" >&2; exit 1; }

sbatchCmd() {
    if [ "$DRY_RUN" = 1 ]; then
        echo "sbatch $*" >&2
        echo "<job$RANDOM>"
    else
        sbatch --parsable "$@"
    fi
}

# -------- 1. filter runs --------
jobIds=()
taskDirs=()
for k in $(seq 1 "$N_RUNS"); do
    taskDir="misc/filter_tasks_run$k"
    if [ -n "$(ls -A "$taskDir" 2>/dev/null)" ]; then
        echo "Error: $taskDir is not empty, move or delete it first" >&2
        exit 1
    fi
    jobIds+=("$(sbatchCmd --array=1-"$nInstances" -p "$PARTITION" ${CONSTRAINT:+-C "$CONSTRAINT"} \
        --export=ALL,RUN_ID="$k",JULIA_BIN="$JULIA_BIN" scripts/instance_filter/filter_array.sh)")
    taskDirs+=("$taskDir")
done

# -------- 2. compare once all runs are done --------
dependency="afterany:$(IFS=:; echo "${jobIds[*]}")"
[ "$DRY_RUN" = 1 ] || mkdir -p misc/slurm_logs
compareJob=$(sbatchCmd --job-name=fpfw-filter-compare -p "$PARTITION" --time=00:10:00 --mem=4G \
    --dependency="$dependency" --output=misc/slurm_logs/filter_compare_%j.out \
    --wrap="${JULIA_BIN:+PATH=$JULIA_BIN:\$PATH }julia --project scripts/instance_filter/compare_filter_runs.jl $OUT_DIR ${taskDirs[*]}")

echo "Submitted $N_RUNS filter runs over $nInstances instances: ${jobIds[*]}"
echo "Compare job $compareJob writes $OUT_DIR/aggregated.csv"

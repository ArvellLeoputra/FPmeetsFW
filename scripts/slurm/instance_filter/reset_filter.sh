#!/bin/bash

# Wipe filter_array.sh's output before a fresh submission (stale logs/CSVs from
# a previous/failed array run) and create misc/slurm_logs, which SLURM needs
# before any task starts. Run this ONCE by hand before `sbatch filter_array.sh`
# — never from inside the array job itself, since with 240 concurrent tasks a
# per-task rm -rf would race and delete other tasks' in-progress/finished output.
#
# Usage: ./reset_filter.sh               (clears misc/filter_tasks)
#        RUN_ID=1 ./reset_filter.sh      (clears misc/filter_tasks_run1, same RUN_ID as the sbatch)

FPFW_DIR="/home/htc/aleoputra/project/FPmeetsFW"
OUT_DIR="$FPFW_DIR/misc/filter_tasks${RUN_ID:+_run$RUN_ID}"

rm -rf "$FPFW_DIR/misc/slurm_logs" "$OUT_DIR"
mkdir -p "$FPFW_DIR/misc/slurm_logs" "$OUT_DIR"

echo "Reset $FPFW_DIR/misc/slurm_logs and $OUT_DIR"

#!/bin/bash
# Rerun one instance into an existing result folder (e.g. after a crashed task).
# Usage: ./rerun_instance.sh [-R] [-x] <instance> <folder> [walltime]
#   -R   run via warmup.jl (untimed warm-up solve first)
#   -x   exclusive node, use it if the sweep ran with -x
#   e.g. ./rerun_instance.sh -R neos-5114902-kasavu dive-fix/fpfw_extens_man_vanilla_unitary_dive_s1

set -euo pipefail

USE_WARMUP=0
EXCLUSIVE=0
while getopts "Rx" opt; do
    case "$opt" in
        R) USE_WARMUP=1 ;;
        x) EXCLUSIVE=1 ;;
        *) echo "Usage: ./rerun_instance.sh [-R] [-x] <instance> <folder> [walltime]" >&2; exit 1 ;;
    esac
done
shift $((OPTIND - 1))

if [ $# -lt 2 ]; then
    echo "Usage: ./rerun_instance.sh [-R] [-x] <instance> <folder> [walltime]" >&2
    exit 1
fi

INSTANCE_BASENAME="$1"
FOLDER="$2"
TIME_LIMIT="${3:-1:00:00}"

RUNNER="main.jl"
[ "$USE_WARMUP" = 1 ] && RUNNER="warmup.jl"

FPFW_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"   # repo root
PROJECT_DIR="${PROJECT_DIR:-$(dirname "$FPFW_DIR")}"                # holds compResult/ and instances/
source "$FPFW_DIR/scripts/cluster.env"
INSTANCE_DIR="${INSTANCE_DIR:-$PROJECT_DIR/instances/miplib_selected}"
COMP_RESULT="$PROJECT_DIR/compResult"
RESULT_DIR="$COMP_RESULT/$FOLDER"
CONFIG="$RESULT_DIR/config.cfg"

INSTANCE_PATH="$INSTANCE_DIR/${INSTANCE_BASENAME}.mps.gz"
if [ ! -f "$INSTANCE_PATH" ]; then
    echo "Error: $INSTANCE_PATH not found" >&2
    exit 1
fi
if [ ! -f "$CONFIG" ]; then
    echo "Error: $CONFIG not found (written by submit_sweep.sh)" >&2
    exit 1
fi

INSTANCE_RESULT_DIR="$RESULT_DIR/$INSTANCE_BASENAME"
mkdir -p "$INSTANCE_RESULT_DIR"

if [ -n "$CONSTRAINT" ]; then
    constraint_line="#SBATCH --constraint=$CONSTRAINT"
else
    constraint_line="# (no node constraint)"
fi
if [ "$EXCLUSIVE" = 1 ]; then
    excl_line="#SBATCH --exclusive"
else
    excl_line="# (shared node)"
fi
if [ -n "$JULIA_BIN" ]; then
    julia_path_line="export PATH=\"$JULIA_BIN:\$PATH\""
else
    julia_path_line="# julia from the PATH of the submitting shell"
fi

sbatch <<EOF
#!/bin/bash
#SBATCH --job-name=single_${INSTANCE_BASENAME}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=$TIME_LIMIT
#SBATCH --partition=$PARTITION
$constraint_line
$excl_line
#SBATCH --output=$INSTANCE_RESULT_DIR/slurm_job.out
#SBATCH --error=$INSTANCE_RESULT_DIR/slurm_job.err

$julia_path_line

echo "Running instance: $INSTANCE_PATH"
echo "Config: $CONFIG"
echo "Node: \$(hostname)"

julia --project="$FPFW_DIR" "$FPFW_DIR/$RUNNER" "$INSTANCE_PATH" "$CONFIG" "resultsDir=$INSTANCE_RESULT_DIR"
EOF

echo "Submitted single run: $INSTANCE_BASENAME -> $FOLDER (walltime=$TIME_LIMIT, runner=$RUNNER, exclusive=$EXCLUSIVE)"

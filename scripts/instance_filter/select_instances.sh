#!/bin/bash
# Copy the instances with status - in data/instance_status.csv into the selected folder.
# Usage: bash scripts/instance_filter/select_instances.sh [fullDir] [selectedDir]

set -euo pipefail

FPFW_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
fullDir="${1:-$FPFW_DIR/../instances/miplib_full}"
selectedDir="${2:-$FPFW_DIR/../instances/miplib_selected}"

if [ -n "$(ls -A "$selectedDir" 2>/dev/null)" ]; then
    echo "Error: $selectedDir is not empty, move or delete it first" >&2
    exit 1
fi
mkdir -p "$selectedDir"
n=0
while IFS=, read -r name status; do
    [ "$status" = "-" ] || continue
    cp "$fullDir/$name.mps.gz" "$selectedDir/"
    n=$((n + 1))
done < <(tail -n +2 "$FPFW_DIR/data/instance_status.csv")

echo "Copied $n instances into $selectedDir"

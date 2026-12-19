#!/bin/bash
# =============================================================================
# concatenate_per_branch_stats.sh
#
# Concatenates Gubbins per_branch_statistics.csv files from all clusters
# into a single combined CSV with a Cluster column appended.
#
# Usage:
#   bash concatenate_per_branch_stats.sh <alignment_type>
#
# Where <alignment_type> is either:
#   all_core_genes
#   corekaburra_only_genes
#
# Example:
#   bash concatenate_per_branch_stats.sh all_core_genes
# =============================================================================

set -euo pipefail
source "$(dirname "$0")/../config.sh"

BASE_DIR="$GUBBINS_RESULTS_DIR"

if [ "$#" -ne 1 ]; then
    echo "Usage: bash concatenate_per_branch_stats.sh <all_core_genes|corekaburra_only_genes>"
    exit 1
fi

ALIGNMENT_TYPE="$1"
WORK_DIR="${BASE_DIR}/${ALIGNMENT_TYPE}"
OUTPUT="${WORK_DIR}/combined_per_branch_statistics.csv"

# Find all per_branch_statistics files for this alignment type
shopt -s nullglob
FILES=("${WORK_DIR}"/gubbins_output_cluster_*.per_branch_statistics.csv)

if [ "${#FILES[@]}" -eq 0 ]; then
    echo "[ERROR] No per_branch_statistics.csv files found in ${WORK_DIR}"
    echo "        Has Gubbins finished running?"
    exit 1
fi

echo "[INFO] Found ${#FILES[@]} per_branch_statistics file(s) in ${WORK_DIR}"

# Write header from the first file, with Cluster column appended
FIRST_FILE="${FILES[0]}"
HEADER=$(head -n 1 "${FIRST_FILE}")
printf "%s\tCluster\n" "${HEADER}" > "${OUTPUT}"

# Append data from each file, skipping its header, with cluster ID appended
for FILE in "${FILES[@]}"; do
    CLUSTER=$(basename "${FILE}" | sed -E 's/gubbins_output_cluster_([0-9]+)\..*/\1/')
    N_LINES=$(tail -n +2 "${FILE}" | wc -l)
    echo "[INFO] Cluster ${CLUSTER}: ${N_LINES} row(s)"
    tail -n +2 "${FILE}" | awk -v c="${CLUSTER}" -F'\t' 'BEGIN{OFS="\t"} {print $0, c}' >> "${OUTPUT}"
done

TOTAL=$(tail -n +2 "${OUTPUT}" | wc -l)
echo "[DONE] Combined file written to: ${OUTPUT}"
echo "       Total rows (excluding header): ${TOTAL}"

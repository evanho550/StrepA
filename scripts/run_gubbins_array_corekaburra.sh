#!/bin/bash
# =============================================================================
# run_gubbins_array_corekaburra.sh
#
# Runs Gubbins on per-cluster alignments from the Corekaburra syntenic
# alignment (strep_core_corekaburra_alignment.fasta, 1203 genes).
#
# Submit after running subset_alignment_by_cluster.py — use the
# --array value it prints at the end, e.g.:
#
#   sbatch --array=1-15 run_gubbins_array_corekaburra.sh
# =============================================================================

#SBATCH --job-name=gubbins_corekaburra
#SBATCH --mail-type=ALL
#SBATCH --mail-user=evho@ucsc.edu
#SBATCH --output=gubbins_results/corekaburra_only_genes/logs/gubbins_%A_%a.out
#SBATCH --error=gubbins_results/corekaburra_only_genes/logs/gubbins_%A_%a.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --account=pi-jkoc
#SBATCH --partition=lab-colibri-hmem

set -euo pipefail
: "${PROJECT_ROOT:?PROJECT_ROOT is not set. Run: source config.sh before sbatch}"

# =============================================================================
# CONFIG
# =============================================================================
WORK_DIR="$GUBBINS_RESULTS_DIR/corekaburra_only_genes"
TREE_BUILDER="raxmlng"
MODEL="GTRGAMMA"
MIN_SNPS=3
# =============================================================================

module load gubbins

# RAxML-NG oversubscription workaround
# On hyperthreaded nodes, SLURM allocates logical CPUs but RAxML-NG counts
# physical cores, triggering a false oversubscription error. We create a
# temporary wrapper that injects --force perf_threads into every raxml-ng
# call, then place it first in PATH so Gubbins picks it up transparently.
# Using --tree-args in Gubbins 3.4 causes a conflicting --search/--search1
# bug, so this wrapper approach is used instead.
REAL_RAXML=$(which raxml-ng)
RAXML_WRAPPER_DIR=$(mktemp -d)
printf '#!/bin/bash\nexec "%s" --force perf_threads "$@"\n' "${REAL_RAXML}" \
    > "${RAXML_WRAPPER_DIR}/raxml-ng"
chmod +x "${RAXML_WRAPPER_DIR}/raxml-ng"
export PATH="${RAXML_WRAPPER_DIR}:${PATH}"

CLUSTER_ID="${SLURM_ARRAY_TASK_ID}"
INPUT_FILE="gubbins_input_cluster_${CLUSTER_ID}.aln"
OUTPUT_PREFIX="gubbins_output_cluster_${CLUSTER_ID}"

# Change into WORK_DIR so ALL gubbins output (intermediates + finals) lands here
cd "${WORK_DIR}"

echo "============================================================"
echo "[$(date)] Gubbins | Corekaburra genes | Cluster ${CLUSTER_ID}"
echo "  Job ID   : ${SLURM_ARRAY_JOB_ID}_${CLUSTER_ID}"
echo "  Working  : ${WORK_DIR}"
echo "  Input    : ${INPUT_FILE}"
echo "  Output   : ${OUTPUT_PREFIX}"
echo "  Builder  : ${TREE_BUILDER}  Model: ${MODEL}"
echo "  Threads  : ${SLURM_CPUS_PER_TASK}"
echo "============================================================"

if [ ! -f "${INPUT_FILE}" ]; then
    echo "[ERROR] Input file not found: ${WORK_DIR}/${INPUT_FILE}"
    echo "        Did subset_alignment_by_cluster.py run successfully?"
    exit 1
fi

N_SEQS=$(grep -c "^>" "${INPUT_FILE}")
echo "[INFO] Alignment contains ${N_SEQS} sequences."

run_gubbins.py \
    --prefix          "${OUTPUT_PREFIX}" \
    --threads         "${SLURM_CPUS_PER_TASK}" \
    --tree-builder    "${TREE_BUILDER}" \
    --model           "${MODEL}" \
    --min-snps        "${MIN_SNPS}" \
    --min-window-size 100 \
    --max-window-size 10000 \
    "${INPUT_FILE}"

# Clean up raxml-ng wrapper
rm -rf "${RAXML_WRAPPER_DIR}"

echo "[$(date)] Finished | Cluster ${CLUSTER_ID}"

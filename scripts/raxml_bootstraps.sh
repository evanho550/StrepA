#!/bin/bash
#SBATCH --job-name=raxml_bootstrap
#SBATCH --mail-type=ALL
#SBATCH --mail-user=evho@ucsc.edu
#SBATCH --partition=lab-colibri,lab-colibri-hmem
#SBATCH --qos=pi-jkoc
#SBATCH --account=pi-jkoc
#SBATCH --output=raxml_results/bootstrap_logs/bootstrap_%A_%a.out
#SBATCH --error=raxml_results/bootstrap_logs/bootstrap_%A_%a.err
#SBATCH --array=3,8,10,17,19,22,29,31,32,36,37,40,46,48,49,51,53,57,58,60,61,62,63,64,65,66,67,69,70,71,72,73,74,75,76,77,78,79,80,81,82,83,84,85,86,87,88,89,90,91,92,93,94,95,96,97,98,99,100%5
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=20G

: "${PROJECT_ROOT:?PROJECT_ROOT is not set. Run: source config.sh before sbatch}"
# NOTE: the --array line above is the set of replicate IDs submitted in this particular run.
# 200 bootstrap replicates were run in total: IDs 1-100 with this script, IDs 101-200 with the same script using --array=101-200%8.
# Replicates that hit the time limit were resubmitted with a longer --time.
# ── Paths ────────────────────────────────────────────────────────────────────
RESULTS="$RAXML_RESULTS_DIR"
MSA=${RESULTS}/core_genome_dedup_parse.raxml.rba
OUTDIR=${RESULTS}/bootstrap

mkdir -p "${OUTDIR}"

# ── Environment ──────────────────────────────────────────────────────────────
module load raxml-ng/1.2.0

# ── Per-task setup ───────────────────────────────────────────────────────────
RUN_ID=${SLURM_ARRAY_TASK_ID}

# Seed derived from task ID + $RANDOM to avoid collisions across 1000 tasks
SEED=$(( RUN_ID * 7919 + RANDOM ))

echo "Bootstrap replicate ${RUN_ID} / 1000"
echo "Seed: ${SEED}"
echo "Started: $(date)"

# Skip if this replicate already completed
if [ -f "${OUTDIR}/bootstrap_${RUN_ID}.raxml.bootstraps" ]; then
    echo "Replicate ${RUN_ID} already complete, skipping."
    exit 0
fi

# ── RAxML-NG bootstrap ───────────────────────────────────────────────────────
raxml-ng --bootstrap \
    --msa    "${MSA}" \
    --model  GTR+G \
    --bs-trees 1 \
    --seed   ${SEED} \
    --prefix "${OUTDIR}/bootstrap_${RUN_ID}" \
    --threads 8 \
    --force perf_threads

echo "Finished replicate ${RUN_ID}: $(date)"

#!/bin/bash
#SBATCH --job-name=genomegaML
#SBATCH --account=pi-jkoc
#SBATCH --partition=lab-colibri-hmem
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=evho@ucsc.edu
#SBATCH --output=genomegamap_analysis/ml_estimation/slurm_logs/ml_%A_%a.out
#SBATCH --error=genomegamap_analysis/ml_estimation/slurm_logs/ml_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --array=0-3

: "${PROJECT_ROOT:?PROJECT_ROOT is not set. Run: source config.sh before sbatch}"
# ---- Load GenomegaMap ----
module load gcat

# NOTE: this copy is set for the 4-gene rerun (--array=0-3, alignment_xmls_filtered -> alignment_MLs_filtered).
# The main run used XML_DIR=.../ml_estimation/alignment_xmls, OUT_DIR=.../ml_estimation/alignment_MLs,
# and was submitted with: sbatch --array=0-$((N-1))
# ---- Paths (absolute, so script works from any directory) ----
XML_DIR="$GENOMEGAMAP_DIR/ml_estimation/alignment_xmls_filtered"
OUT_DIR="$GENOMEGAMAP_DIR/ml_estimation/alignment_MLs_filtered"

# ---- Ensure output directory exists ----
mkdir -p "$OUT_DIR"

# ---- Build sorted list of XMLs and pick this task's file ----
mapfile -t XML_FILES < <(ls "${XML_DIR}"/*.xml | sort)
TOTAL=${#XML_FILES[@]}

if [ "${SLURM_ARRAY_TASK_ID}" -ge "${TOTAL}" ]; then
    echo "Index ${SLURM_ARRAY_TASK_ID} out of range (total: ${TOTAL})"
    exit 1
fi

XML_FILE="${XML_FILES[${SLURM_ARRAY_TASK_ID}]}"
BASENAME=$(basename "$XML_FILE" .xml)

echo "Task ${SLURM_ARRAY_TASK_ID}/${TOTAL}: running ML for ${BASENAME}"

# ---- Run GenomegaMap ----
gcat "$XML_FILE" > "$OUT_DIR/${BASENAME}.ML"

echo "Done: ${BASENAME}"

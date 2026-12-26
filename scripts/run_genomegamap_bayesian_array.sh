#!/bin/bash
#SBATCH --job-name=genomegamap_bayesian
#SBATCH --account=pi-jkoc
#SBATCH --qos=pi-jkoc
#SBATCH --partition=lab-colibri-hmem
#SBATCH --array=1-3439%30
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=12:00:00
#SBATCH --output=genomegamap_analysis/bayesian_inference/slurm_logs/bayesian_%A_%a.out
#SBATCH --error=genomegamap_analysis/bayesian_inference/slurm_logs/bayesian_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=evho@ucsc.edu

: "${PROJECT_ROOT:?PROJECT_ROOT is not set. Run: source config.sh before sbatch}"
module load gcat

GENE_LIST="$GENOMEGAMAP_DIR/bayesian_inference/bayesian_xmls/gene_list.txt"
XML_DIR="$GENOMEGAMAP_DIR/bayesian_inference/bayesian_xmls"

GENE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$GENE_LIST")

if [ -z "$GENE" ]; then
    echo "ERROR: No gene at line ${SLURM_ARRAY_TASK_ID} of gene list"
    exit 1
fi

echo "Task ${SLURM_ARRAY_TASK_ID}: ${GENE}"

echo "  Starting chain a..."
gcat "${XML_DIR}/${GENE}.a.xml"
if [ $? -ne 0 ]; then
    echo "ERROR: chain a failed for ${GENE}"
    exit 1
fi
echo "  Chain a done."

echo "  Starting chain b..."
gcat "${XML_DIR}/${GENE}.b.xml"
if [ $? -ne 0 ]; then
    echo "ERROR: chain b failed for ${GENE}"
    exit 1
fi
echo "  Chain b done."

echo "Task ${SLURM_ARRAY_TASK_ID} complete: ${GENE}"

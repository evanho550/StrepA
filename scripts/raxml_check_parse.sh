#!/bin/bash
#SBATCH --job-name=raxml_check_parse
#SBATCH --mail-type=ALL
#SBATCH --mail-user=evho@ucsc.edu
#SBATCH --output=raxml_check_parse_%j.log
#SBATCH --error=raxml_check_parse_%j.err
#SBATCH --mem=16G
#SBATCH --time=00:30:00

: "${PROJECT_ROOT:?PROJECT_ROOT is not set. Run: source config.sh before sbatch}"
module load raxml-ng/1.2.0

PANAROO_DIR="$PANAROO_RESULTS_DIR"
ALN=${PANAROO_DIR}/ref_guided_core_gene_alignment_dedup.aln
OUT="$RAXML_RESULTS_DIR"

mkdir -p ${OUT}

# Step 1: Check deduplicated alignment
echo "[INFO] Running alignment check..."
raxml-ng --check \
    --msa ${ALN} \
    --model GTR+G \
    --prefix ${OUT}/core_genome_dedup_check \
    --threads 1

# Step 2: Parse if check passed
if [ $? -eq 0 ]; then
    echo "[INFO] Check passed, running parse..."
    raxml-ng --parse \
        --msa ${ALN} \
        --model GTR+G \
        --prefix ${OUT}/core_genome_dedup_parse \
        --threads 1
else
    echo "[ERROR] Alignment check failed — fix errors before proceeding."
    exit 1
fi

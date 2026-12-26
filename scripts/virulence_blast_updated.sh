#!/bin/bash
#SBATCH --job-name=virulence_blastp
#SBATCH --partition=lab-colibri-hmem
#SBATCH --account=pi-jkoc
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=blastp_results/blastp_%j.out
#SBATCH --error=blastp_results/blastp_%j.err

: "${PROJECT_ROOT:?PROJECT_ROOT is not set. Run: source config.sh before sbatch}"

# ============================
# Paths
# ============================
QUERY="$PANAROO_RESULTS_DIR/all_longest_proteins_updated.faa"
DB="$VIRULENCE_DB"
OUTDIR="$BLASTP_RESULTS_DIR"
OUTFILE="${OUTDIR}/blastp_virulence_all_longest.tsv"

mkdir -p "${OUTDIR}"

# ============================
# Run BLASTP
# ============================
module load blast

blastp \
  -query "${QUERY}" \
  -db "${DB}" \
  -out "${OUTFILE}" \
  -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen" \
  -evalue 1e-5 \
  -max_target_seqs 5 \
  -max_hsps 1 \
  -num_threads 8

echo "BLAST search completed!"
echo "Output written to: ${OUTFILE}"

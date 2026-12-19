#!/bin/bash
#SBATCH --job-name=coinfinder_asso
#SBATCH --mail-type=ALL
#SBATCH --mail-user=evho@ucsc.edu
#SBATCH --account=pi-jkoc
#SBATCH --qos=pi-jkoc
#SBATCH --partition=lab-colibri-hmem
#SBATCH --output=coinfinder_results/logs/coinfinder_%j.log
#SBATCH --error=coinfinder_results/logs/coinfinder_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=64G

# Load coinfinder
module load coinfinder
: "${PROJECT_ROOT:?PROJECT_ROOT is not set. Run: source config.sh before sbatch}"

# Run coinfinder
coinfinder \
    -i "$COINFINDER_RESULTS_DIR/gene_genome_presence_all_genes.tsv" \
    -p "$RAXML_RESULTS_DIR/core_genome_search.raxml.bestTree" \
    -a \
    -m \
    -g \
    -r \
    -U 0.95 \
    -F 0.15 \
    -o "$COINFINDER_RESULTS_DIR/coin_asso" \
    -x 24

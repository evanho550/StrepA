#!/bin/bash
#SBATCH --job-name=fastbaps
#SBATCH --mail-type=ALL
#SBATCH --mail-user=evho@ucsc.edu
#SBATCH --output=fastbaps_%j.log
#SBATCH --error=fastbaps_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --time=06:00:00
#SBATCH --partition=lab-colibri-hmem
#SBATCH --qos=pi-jkoc
#SBATCH --account=pi-jkoc

module load miniconda3
: "${PROJECT_ROOT:?PROJECT_ROOT is not set. Run: source config.sh before sbatch}"
conda activate "$ALIGNMENT_ENV"

Rscript "$REPO_DIR/scripts/fastbaps_analysis.R"

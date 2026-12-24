#!/bin/bash
# run_all.slurm - run the whole E-MTAB-8175 reproduction on King's CREATE HPC.
#
# Usage (from the project folder on CREATE):
#   module load anaconda3        # or: module load mamba / miniforge (check `module avail`)
#   conda env create -f env/modern_environment.yml     # first time only
#   sbatch scripts/modern_pipeline/run_all.slurm
#
# Yeast is small: 8 CPUs, 16 GB RAM and 2 hours is plenty (a laptop also works).
#SBATCH --job-name=emtab8175
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out

set -euo pipefail
mkdir -p logs
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate emtab8175

export THREADS=${SLURM_CPUS_PER_TASK:-8}

bash scripts/modern_pipeline/0_reference.sh
bash scripts/modern_pipeline/1_download.sh
bash scripts/modern_pipeline/2_qc_trim.sh
bash scripts/modern_pipeline/3_star_align.sh
bash scripts/modern_pipeline/4_featurecounts.sh
multiqc -f -o data/qc/multiqc data/qc data/bam data/processed_data/counts
Rscript scripts/modern_pipeline/5_deseq2.R
python  scripts/modern_pipeline/7_go.py          # builds gene sets used by the figures
Rscript scripts/modern_pipeline/6_figures.R
python  scripts/modern_pipeline/8_compare_with_paper.py
Rscript -e 'rmarkdown::render("scripts/Modern_Pipeline.Rmd")'   # knits the notebook to HTML

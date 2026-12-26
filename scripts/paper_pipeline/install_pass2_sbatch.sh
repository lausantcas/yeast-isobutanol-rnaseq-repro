#!/bin/bash
#SBATCH --job-name=install_pass2
#SBATCH --partition=msc_appbio
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=logs/install_pass2_%j.log

# Pass 2 tools: STAR (aligner) and subread (contains featureCounts)
source /scratch/grp/msc_appbio/conda-setup.sh
conda create -p /scratch/grp/msc_appbio/cloud_group_6/env/pass2 -c bioconda -c conda-forge star subread samtools -y

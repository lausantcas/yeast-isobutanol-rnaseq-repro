#!/bin/bash
#SBATCH --job-name=install_picard
#SBATCH --partition=msc_appbio
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=logs/install_picard_%j.log

# Install Picard 1.126 (paper used 1.105, not on bioconda; 1.126 is the nearest 1.x with a maintained build)
source /scratch/grp/msc_appbio/conda-setup.sh
conda create -p /scratch/grp/msc_appbio/cloud_group_6/env/picard -c bioconda -c conda-forge picard=1.126 -y

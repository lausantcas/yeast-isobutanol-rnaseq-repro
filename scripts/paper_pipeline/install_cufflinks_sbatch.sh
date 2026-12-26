#!/bin/bash
#SBATCH --job-name=install_cufflinks
#SBATCH --partition=msc_appbio
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=logs/install_cufflinks_%j.log

# Install Cufflinks 2.2.1 (includes Cuffdiff) - same version as the paper
source /scratch/grp/msc_appbio/conda-setup.sh
conda create -p /scratch/grp/msc_appbio/cloud_group_6/env/cufflinks -c bioconda -c conda-forge cufflinks=2.2.1 -y

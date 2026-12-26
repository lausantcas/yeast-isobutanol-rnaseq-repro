#!/bin/bash
#SBATCH --job-name=install_rseqc
#SBATCH --partition=msc_appbio
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=logs/install_rseqc_%j.log

# Install RSeQC (strandedness check) + tools to convert the GTF to BED
source /scratch/grp/msc_appbio/conda-setup.sh
conda create -p /scratch/grp/msc_appbio/cloud_group_6/env/rseqc -c bioconda -c conda-forge rseqc ucsc-gtftogenepred ucsc-genepredtobed -y

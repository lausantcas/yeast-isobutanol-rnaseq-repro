#!/bin/bash
# STEP 3: Get the reference and build the index
# Question: what do we line the reads up against?
# Genome: S. cerevisiae S288C, R64-1-1 (GCA_000146045.2), Ensembl release 2026-07, unmasked
# Tool: Bowtie2 v2.2.5 (installed with TopHat, conda env: env/tophat)
# Run from: /scratch/grp/msc_appbio/cloud_group_6, on a compute node (srun)

source /scratch/grp/msc_appbio/conda-setup.sh
conda activate /scratch/grp/msc_appbio/cloud_group_6/env/tophat

cd data/reference
ENS=https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/000/146/045/2/community/2018_10

# Genome = the DNA letters; gene file (GTF) = where the genes are
wget -O yeast_genome.fa.bgz "$ENS/genome/unmasked.fa.bgz"
wget -O yeast_genes.gtf.gz  "$ENS/geneset/genes.gtf.gz"

# Unzip (the tools need plain text files)
zcat yeast_genome.fa.bgz > yeast_genome.fa
zcat yeast_genes.gtf.gz  > yeast_genes.gtf

# Check the two files use the same chromosome names (I-XVI, Mito): both columns must match
paste <(grep ">" yeast_genome.fa | cut -d" " -f1 | tr -d ">" | sort) \
      <(cut -f1 yeast_genes.gtf | grep -v "^#" | sort -u)

# Build the Bowtie2 index (6 .bt2 files)
# Note: bowtie2-build v2.2.5 does not support --threads
mkdir -p bowtie2_index
bowtie2-build yeast_genome.fa bowtie2_index/yeast_genome
ls -lh bowtie2_index

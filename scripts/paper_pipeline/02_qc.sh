#!/bin/bash
# STEP 2: Quality check
# Question: is the data good enough to use?
# Tools: FastQC v0.13.0, MultiQC v1.35 (conda env: env/qc)
# Run from: /scratch/grp/msc_appbio/cloud_group_6, on a compute node (srun)

source /scratch/grp/msc_appbio/conda-setup.sh
conda activate /scratch/grp/msc_appbio/cloud_group_6/env/qc

mkdir -p members/afnan/qc

# One QC report per FASTQ file (4 CPUs). Note: this FastQC version needs --outdir, not -o
fastqc -t 4 --outdir members/afnan/qc data/raw_data/*.fastq.gz

# Combine all 16 reports into one page
multiqc members/afnan/qc --outdir members/afnan/qc

# Result: good quality (Phred 32-37), adapters < 1% -> no trimming, as in the paper.
# Top overrepresented sequences = 18S/25S rRNA (checked with BLASTn).

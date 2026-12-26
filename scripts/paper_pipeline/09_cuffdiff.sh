#!/bin/bash
#SBATCH --job-name=cuffdiff
#SBATCH --partition=msc_appbio
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --output=logs/cuffdiff_%j.log

# STEP 8: Find changed genes (differential expression), as in the paper
# Question: which genes change between conditions?
# Tool: Cuffdiff 2.2.1 (same version as the paper)
# Same settings as Cufflinks: rRNA/tRNA/ncRNA masked, fr-firststrand
# Groups: commas join replicates, spaces separate conditions

source /scratch/grp/msc_appbio/conda-setup.sh
conda activate /scratch/grp/msc_appbio/cloud_group_6/env/cufflinks

GTF=data/reference/yeast_genes.gtf
MASK=data/reference/mask_rRNA_tRNA_ncRNA.gtf
B=members/afnan/dedup
OUT=members/afnan/de/cuffdiff

mkdir -p $OUT
cuffdiff -p 4 --no-update-check -M $MASK --library-type fr-firststrand \
  -L wt_0,wt_iBuOH,gln3_0,gln3_iBuOH \
  -o $OUT $GTF \
  $B/wt_0_rep1.dedup.bam,$B/wt_0_rep2.dedup.bam \
  $B/wt_iBuOH_rep1.dedup.bam,$B/wt_iBuOH_rep2.dedup.bam \
  $B/gln3_0_rep1.dedup.bam,$B/gln3_0_rep2.dedup.bam \
  $B/gln3_iBuOH_rep1.dedup.bam,$B/gln3_iBuOH_rep2.dedup.bam
echo "All done"

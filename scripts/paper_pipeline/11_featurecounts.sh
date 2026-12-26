#!/bin/bash
#SBATCH --job-name=featurecounts
#SBATCH --partition=msc_appbio
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/featurecounts_%j.log

# PASS 2, STEP 2: Count reads per gene (modern replacement for Cufflinks)
# Question: how many reads landed on each gene, in each sample?
# -p --countReadPairs : paired-end, so count each read PAIR (fragment) once
# -s 2                : reverse-stranded library (RSeQC result)
# Multi-mapped reads (mostly rRNA) are NOT counted by default

source /scratch/grp/msc_appbio/conda-setup.sh
conda activate /scratch/grp/msc_appbio/cloud_group_6/env/pass2

S=members/afnan/pass2/star
OUT=members/afnan/pass2/counts
mkdir -p $OUT

featureCounts -T 4 -p --countReadPairs -s 2 \
  -a data/reference/yeast_genes.gtf \
  -o $OUT/counts.txt \
  $S/wt_0_rep1/Aligned.sortedByCoord.out.bam $S/wt_0_rep2/Aligned.sortedByCoord.out.bam \
  $S/wt_iBuOH_rep1/Aligned.sortedByCoord.out.bam $S/wt_iBuOH_rep2/Aligned.sortedByCoord.out.bam \
  $S/gln3_0_rep1/Aligned.sortedByCoord.out.bam $S/gln3_0_rep2/Aligned.sortedByCoord.out.bam \
  $S/gln3_iBuOH_rep1/Aligned.sortedByCoord.out.bam $S/gln3_iBuOH_rep2/Aligned.sortedByCoord.out.bam
echo "All done"

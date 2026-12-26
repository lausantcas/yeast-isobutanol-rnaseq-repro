#!/bin/bash
# STEP 4b: How much of each sample is rRNA?
# Why: wt_0_rep1 had 82% multi-mapped reads and ~7.1 M alignments on chromosome XII.
#      XII holds the rRNA genes (two identical copies), so rRNA reads match 2+ places.
# Tool: samtools (conda env: env/samtools)
# Run from: /scratch/grp/msc_appbio/cloud_group_6, on a compute node (srun)

source /scratch/grp/msc_appbio/conda-setup.sh
conda activate /scratch/grp/msc_appbio/cloud_group_6/env/samtools

OUT=members/afnan/aligned
# All 24 genes labelled rRNA in the GTF (22 on XII, 2 in Mito)
RRNA="XII:451000-490000 Mito:6546-8194 Mito:58009-62447"

echo -e "sample\taligned_reads\trRNA_reads\tpercent_rRNA" > $OUT/rrna_summary.tsv
for bam in $OUT/*/accepted_hits.bam
do
  s=$(basename $(dirname $bam))
  [ -f $bam.bai ] || samtools index $bam            # index once (table of contents)
  total=$(samtools view -c -F 256 $bam)              # each read counted once
  rrna=$(samtools view -c -F 256 $bam $RRNA)         # reads on rRNA genes
  pct=$(awk -v a=$rrna -v b=$total 'BEGIN{printf "%.1f", a/b*100}')
  echo -e "$s\t$total\t$rrna\t$pct" >> $OUT/rrna_summary.tsv
done
column -t $OUT/rrna_summary.tsv
# wt_0_rep1: 2,629,928 aligned, 2,164,220 rRNA = 82.3%

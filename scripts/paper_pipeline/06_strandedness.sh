#!/bin/bash
# STEP 5: Strandedness
# Question: do the reads remember which DNA strand they came from?
# Why: the paper doesn't say, and the counting step needs to know
# Tool: RSeQC infer_experiment.py (conda env: env/rseqc)
# Run from: /scratch/grp/msc_appbio/cloud_group_6, on a compute node (srun)

source /scratch/grp/msc_appbio/conda-setup.sh
conda activate /scratch/grp/msc_appbio/cloud_group_6/env/rseqc

# RSeQC needs genes in BED format: GTF -> genePred -> BED
gtfToGenePred data/reference/yeast_genes.gtf data/reference/yeast_genes.genePred
genePredToBed data/reference/yeast_genes.genePred data/reference/yeast_genes.bed

# Check one sample from each strain
for s in wt_0_rep1 gln3_iBuOH_rep2
do
  echo "== $s =="
  infer_experiment.py -i members/afnan/aligned/$s/accepted_hits.bam -r data/reference/yeast_genes.bed
done

# Result: ~93% of reads "1+-,1-+,2++,2--" in both -> reverse-stranded (fr-firststrand)
# Use: Cufflinks --library-type fr-firststrand ; featureCounts -s 2

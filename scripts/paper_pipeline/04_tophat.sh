#!/bin/bash
# STEP 4: Align the reads (Pass 1, closest to the paper)
# Question: where in the genome did each read come from?
# Tool: TopHat v2.0.13 (paper used 2.0.9, which is no longer on bioconda), default settings
# Run from: /scratch/grp/msc_appbio/cloud_group_6, on a compute node (srun)
#   nohup bash scripts/04_tophat.sh > logs/tophat_all.log 2>&1 &

source /scratch/grp/msc_appbio/conda-setup.sh
conda activate /scratch/grp/msc_appbio/cloud_group_6/env/tophat

GTF=data/reference/yeast_genes.gtf                # gene file
INDEX=data/reference/bowtie2_index/yeast_genome   # genome index
RAW=data/raw_data                                 # the reads
OUT=members/afnan/aligned                         # results

for s in wt_0_rep1 wt_0_rep2 wt_iBuOH_rep1 wt_iBuOH_rep2 \
         gln3_0_rep1 gln3_0_rep2 gln3_iBuOH_rep1 gln3_iBuOH_rep2
do
  # Skip samples that are already done
  if [ -f $OUT/$s/align_summary.txt ]; then echo "$s already done, skipping"; continue; fi
  echo "Aligning $s"
  # tophat [settings] GENOME READ1 READ2
  tophat -p 4 -G $GTF -o $OUT/$s $INDEX $RAW/${s}_R1.fastq.gz $RAW/${s}_R2.fastq.gz
done
echo "All done"

# Mapping rate for every sample
grep "overall read mapping rate" $OUT/*/align_summary.txt

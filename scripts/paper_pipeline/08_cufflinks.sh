#!/bin/bash
#SBATCH --job-name=cufflinks
#SBATCH --partition=msc_appbio
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/cufflinks_%j.log

# STEP 7: Count genes (FPKM), as in the paper
# Question: how active is each gene in each sample?
# Tool: Cufflinks 2.2.1 (same version as the paper)
# Input: duplicate-removed BAMs from Picard
# -M mask = ignore rRNA, tRNA and ncRNA (like the paper)
# --library-type fr-firststrand = reverse-stranded library (RSeQC result)

source /scratch/grp/msc_appbio/conda-setup.sh
conda activate /scratch/grp/msc_appbio/cloud_group_6/env/cufflinks

GTF=data/reference/yeast_genes.gtf
MASK=data/reference/mask_rRNA_tRNA_ncRNA.gtf
IN=members/afnan/dedup
OUT=members/afnan/counts

for s in wt_0_rep1 wt_0_rep2 wt_iBuOH_rep1 wt_iBuOH_rep2 gln3_0_rep1 gln3_0_rep2 gln3_iBuOH_rep1 gln3_iBuOH_rep2
do
  # Skip samples already done
  if [ -s $OUT/$s/genes.fpkm_tracking ]; then echo "$s already done, skipping"; continue; fi
  echo "Counting: $s"
  cufflinks -p 4 --no-update-check -G $GTF -M $MASK --library-type fr-firststrand \
    -o $OUT/$s $IN/$s.dedup.bam
done
echo "All done"

# Sanity check: GLN3 (YER040W) should be ~0 in the gln3 deletion samples
for s in $OUT/*/genes.fpkm_tracking; do echo "$(basename $(dirname $s))  $(grep YER040W $s | cut -f10)"; done

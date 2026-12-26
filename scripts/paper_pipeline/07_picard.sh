#!/bin/bash
#SBATCH --job-name=picard
#SBATCH --partition=msc_appbio
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/picard_%j.log

# STEP 6: Remove duplicates (Pass 1, as in the paper)
# Question: are some reads just lab copies of the same RNA fragment?
# Tool: Picard 1.126 MarkDuplicates (paper used 1.105, not on bioconda)
# Run from: /scratch/grp/msc_appbio/cloud_group_6
#   sbatch scripts/07_picard.sh

source /scratch/grp/msc_appbio/conda-setup.sh
conda activate /scratch/grp/msc_appbio/cloud_group_6/env/picard

IN=members/afnan/aligned
OUT=members/afnan/dedup
mkdir -p $OUT

for s in wt_0_rep1 wt_0_rep2 wt_iBuOH_rep1 wt_iBuOH_rep2 gln3_0_rep1 gln3_0_rep2 gln3_iBuOH_rep1 gln3_iBuOH_rep2
do
  # Skip samples already done (the metrics file is written at the end)
  if [ -f $OUT/$s.metrics.txt ]; then echo "$s already done, skipping"; continue; fi
  echo "Removing duplicates: $s"
  # -Xmx4g = let Java use up to 4 GB of memory (bigger samples need more)
  # LENIENT = don't stop on small formatting quirks in TopHat's BAM files
  picard -Xmx4g MarkDuplicates I=$IN/$s/accepted_hits.bam O=$OUT/$s.dedup.bam \
    M=$OUT/$s.metrics.txt REMOVE_DUPLICATES=true VALIDATION_STRINGENCY=LENIENT
done
echo "All done"

# Duplication % for every sample (column 8 of the metrics line)
for f in $OUT/*.metrics.txt; do echo "$(basename $f .metrics.txt)  $(grep -A1 LIBRARY $f | tail -1 | cut -f8)"; done

#!/bin/bash
#SBATCH --job-name=star
#SBATCH --partition=msc_appbio
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/star_%j.log

# PASS 2, STEP 1: Align reads with STAR (modern replacement for TopHat)
# Question: where in the genome did each read come from?

source /scratch/grp/msc_appbio/conda-setup.sh
conda activate /scratch/grp/msc_appbio/cloud_group_6/env/pass2

REF=data/reference
IDX=$REF/star_index
RAW=data/raw_data
OUT=members/afnan/pass2/star

# 1) Build the STAR index once (skip if it already exists)
#    --sjdbGTFfile + --sjdbOverhang 75: use the gene file so STAR knows the splice sites (reads are 75-76 bp)
#    --genomeSAindexNbases 10: needed for small genomes like yeast (default 14 is for human-sized genomes)
if [ ! -f $IDX/SA ]; then
  mkdir -p $IDX
  STAR --runMode genomeGenerate --runThreadN 4 --genomeDir $IDX \
    --genomeFastaFiles $REF/yeast_genome.fa --sjdbGTFfile $REF/yeast_genes.gtf \
    --sjdbOverhang 75 --genomeSAindexNbases 10
fi

# 2) Align each sample
for s in wt_0_rep1 wt_0_rep2 wt_iBuOH_rep1 wt_iBuOH_rep2 gln3_0_rep1 gln3_0_rep2 gln3_iBuOH_rep1 gln3_iBuOH_rep2
do
  if [ -f $OUT/$s/Log.final.out ]; then echo "$s already done, skipping"; continue; fi
  echo "Aligning $s"
  mkdir -p $OUT/$s
  # zcat reads the zipped FASTQs; output = a sorted BAM file
  STAR --runThreadN 4 --genomeDir $IDX \
    --readFilesIn $RAW/${s}_R1.fastq.gz $RAW/${s}_R2.fastq.gz --readFilesCommand zcat \
    --outSAMtype BAM SortedByCoordinate --outFileNamePrefix $OUT/$s/
done
echo "All done"

# Mapping rate for every sample
grep "Uniquely mapped reads %" $OUT/*/Log.final.out

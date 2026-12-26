#!/usr/bin/env bash
# 3_star_align.sh
# Build a STAR index for the yeast genome and align each sample.
#
# Yeast-specific settings:
#   --genomeSAindexNbases 10  : recommended min(14, log2(genome_length)/2 - 1) ~ 10.8
#                               for a 12 Mb genome; the default (14) is for human.
#   --alignIntronMax 5000     : yeast introns are short (almost all < 1 kb), so this
#                               stops STAR inventing huge spurious "introns".
# Output: data/bam/<run>.bam (+ .bai), STAR logs in data/bam/<run>_Log.final.out
set -euo pipefail
THREADS=${THREADS:-2}

mkdir -p data/reference/star data/bam

if [[ ! -s data/reference/star/SA ]]; then
  STAR --runMode genomeGenerate --runThreadN "$THREADS" \
       --genomeDir data/reference/star --genomeFastaFiles data/reference/genome.fa \
       --sjdbGTFfile data/reference/genes.gtf --sjdbOverhang 74 \
       --genomeSAindexNbases 10
fi

tail -n +2 data/raw_data/E-MTAB-8175_samples.tsv | cut -f2 | while read -r run; do
  STAR --runThreadN "$THREADS" --genomeDir data/reference/star \
       --readFilesIn data/trimmed/${run}_1.fq.gz data/trimmed/${run}_2.fq.gz \
       --readFilesCommand zcat \
       --alignIntronMax 5000 --alignMatesGapMax 5000 \
       --outSAMtype BAM SortedByCoordinate \
       --outFileNamePrefix data/bam/${run}_
  mv data/bam/${run}_Aligned.sortedByCoord.out.bam data/bam/${run}.bam
  samtools index data/bam/${run}.bam
done

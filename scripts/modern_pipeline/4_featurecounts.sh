#!/usr/bin/env bash
# 4_featurecounts.sh
# Count read pairs (fragments) per gene with featureCounts.
#   -p --countReadPairs : count fragments, not individual reads (paired-end)
#   -B                  : only count pairs where both mates aligned
#   -s 2                : reverse-stranded (dUTP-type library, as made by the KAPA
#                         RNA HyperPrep kit). Checked on ERR3450095: -s 2 assigns
#                         262k fragments, -s 1 only 21k, -s 0 259k (loses overlapping
#                         antisense genes), so the library is reverse-stranded.
#   -Q 10               : ignore multi-mapping / low-confidence alignments
# Output: data/processed_data/counts/featureCounts.txt (+ .summary)
set -euo pipefail
THREADS=${THREADS:-2}

mkdir -p data/processed_data/counts
runs=$(tail -n +2 data/raw_data/E-MTAB-8175_samples.tsv | cut -f2 | sed 's#^#data/bam/#; s#$#.bam#' | tr '\n' ' ')

featureCounts -T "$THREADS" -p --countReadPairs -B -s ${STRAND:-2} -Q 10 \
  -a data/reference/genes.gtf -o data/processed_data/counts/featureCounts.txt $runs

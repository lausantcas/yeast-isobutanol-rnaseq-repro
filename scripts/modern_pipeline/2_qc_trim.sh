#!/usr/bin/env bash
# 2_qc_trim.sh
# Quality control (FastQC) and adapter/quality trimming (fastp) for each sample.
# fastp auto-detects Illumina adapters for paired-end data and trims low-quality
# 3' ends. Reads shorter than 36 bp after trimming are dropped.
#
# Output: data/trimmed/<run>_{1,2}.fq.gz, data/qc/fastqc_raw/, data/qc/fastp/
set -euo pipefail
THREADS=${THREADS:-2}

mkdir -p data/trimmed data/qc/fastqc_raw data/qc/fastp

fastqc -t "$THREADS" --outdir data/qc/fastqc_raw data/raw_data/fastq/*.fastq.gz

tail -n +2 data/raw_data/E-MTAB-8175_samples.tsv | cut -f2 | while read -r run; do
  fastp \
    -i data/raw_data/fastq/${run}_1.fastq.gz -I data/raw_data/fastq/${run}_2.fastq.gz \
    -o data/trimmed/${run}_1.fq.gz  -O data/trimmed/${run}_2.fq.gz \
    --detect_adapter_for_pe --length_required 36 \
    --thread "$THREADS" \
    --json data/qc/fastp/${run}.json --html data/qc/fastp/${run}.html
done

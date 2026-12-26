#!/usr/bin/env bash
# 1_download.sh
# Download the 16 FASTQ files (8 samples, paired-end) for E-MTAB-8175 from ENA
# and check them against ENA's MD5 checksums.
#
# Runs: ERR3450094-ERR3450101 (ENA project PRJEB33652), listed in data/raw_data/E-MTAB-8175_samples.tsv
# Usage: bash scripts/modern_pipeline/1_download.sh
set -euo pipefail

mkdir -p data/raw_data/fastq
cd data/raw_data/fastq

tail -n +2 ../E-MTAB-8175_samples.tsv | while IFS=$'\t' read -r sample run strain cond rep pairs md5_1 md5_2; do
  # ENA folder layout: vol1/fastq/<first 6 chars>/<00 + last digit>/<run>/
  sub="00${run: -1}"
  base="https://ftp.sra.ebi.ac.uk/vol1/fastq/${run:0:6}/${sub}/${run}"
  for end in 1 2; do
    f="${run}_${end}.fastq.gz"
    [[ -s "$f" ]] || curl -fL --retry 3 -o "$f" "${base}/${f}"
  done
  echo "${md5_1}  ${run}_1.fastq.gz" >> md5.txt
  echo "${md5_2}  ${run}_2.fastq.gz" >> md5.txt
done

md5sum -c md5.txt     # on macOS: use `md5 -r` instead

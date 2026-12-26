#!/bin/bash
# STEP 1: Download the raw reads
# Question: what reads did the experiment produce?
# Data: Kuroda et al. 2019, ArrayExpress E-MTAB-8175, ENA project PRJEB33652
# 8 samples x 2 paired-end files (R1, R2) = 16 FASTQ files
# Run from: /scratch/grp/msc_appbio/cloud_group_6
#   nohup bash scripts/01_download_raw_reads.sh > logs/download.log 2>&1 &

mkdir -p data/raw_data
cd data/raw_data

# Each line: our file name, then the ENA folder/run (from the SDRF's FASTQ links)
for f in "wt_0_rep1 008/ERR3450098" "wt_0_rep2 009/ERR3450099" \
         "wt_iBuOH_rep1 000/ERR3450100" "wt_iBuOH_rep2 001/ERR3450101" \
         "gln3_0_rep1 004/ERR3450094" "gln3_0_rep2 005/ERR3450095" \
         "gln3_iBuOH_rep1 006/ERR3450096" "gln3_iBuOH_rep2 007/ERR3450097"
do
  set -- $f            # $1 = our name, $2 = ENA folder/run
  run=${2#*/}          # just the run ID, e.g. ERR3450098
  for r in 1 2
  do
    # -c resumes a broken download; retries because the ENA FTP server sometimes refuses connections
    wget -c --tries=5 --waitretry=15 -O "$1_R$r.fastq.gz" \
      "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR345/$2/${run}_$r.fastq.gz"
    sleep 10           # short pause so the server doesn't block us
  done
done

# Checks: should be 16 files, and every file should say OK
ls *.fastq.gz | wc -l
gzip -tv *.fastq.gz

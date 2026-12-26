#!/bin/bash
#SBATCH --job-name=tophat
#SBATCH --partition=msc_appbio
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/tophat_sbatch_%j.log
bash scripts/04_tophat.sh

#!/usr/bin/env bash
# 0_reference.sh
# Download the reference genome and annotation: S. cerevisiae S288C R64-1-1,
# the same assembly the paper used, from Ensembl (release 113).
#   - Genome: chromosomes I-XVI + Mito
#   - GTF: Ensembl gene IDs are SGD systematic names (e.g. YAL001C); gene_name
#     holds the standard name (e.g. TFC3), used to label plots.
# Plus GO annotations for yeast (SGD, via the GO Consortium) for 7_go.py.
#
# Output: data/reference/genome.fa, data/reference/genes.gtf, data/reference/sgd.gaf.gz, data/reference/go-basic.obo
set -euo pipefail
E=https://ftp.ensembl.org/pub/release-113

mkdir -p data/reference && cd data/reference
[[ -s genome.fa ]] || curl -fL $E/fasta/saccharomyces_cerevisiae/dna/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa.gz | gunzip > genome.fa
[[ -s genes.gtf ]] || curl -fL $E/gtf/saccharomyces_cerevisiae/Saccharomyces_cerevisiae.R64-1-1.113.gtf.gz | gunzip > genes.gtf
[[ -s sgd.gaf.gz ]]   || curl -fL -o sgd.gaf.gz   https://current.geneontology.org/annotations/sgd.gaf.gz
[[ -s go-basic.obo ]] || curl -fL -o go-basic.obo https://current.geneontology.org/ontology/go-basic.obo

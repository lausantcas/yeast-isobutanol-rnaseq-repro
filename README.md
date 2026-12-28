## REPORT (⚠️ Remove section prior to submission)

[Google Doc for shared report](https://docs.google.com/document/d/1iY1QWf-1SFYnNYGgdLH9CvkblF6jkeuuISCY3d2gN2E/edit?usp=sharing)
Request access to edit :)

# RNA-seq Reproducibility Analysis: Isobutanol Tolerance in Yeast (*Saccharomyces cerevisiae*)

Isobutanol is a promising biofuel alternative to ethanol due to its higher energy density and lower volatility. However, its toxicity to Saccharomyces cerevisiae limits industrial production. Kuroda et al. (2019) found that deleting GND1 or ZWF1 increased isobutanol sensitivity, while deleting GLN3 improved tolerance. Their RNA-seq analysis suggested that isobutanol triggers a nitrogen starvation response, which is reduced in _gln3Δ_ cells.

This project evaluates the reproducibility of these transcriptomic findings by reanalysing the raw RNA-seq dataset (E-MTAB-8175).

Our aims were to:
- Reconstruct the original RNA-seq pipeline as closely as possible using the published methodology.
- Reproduce the reported transcriptional response to isobutanol in wild-type and _gln3Δ_ strains.
- Assess whether the original biological conclusions remain consistent when using modern bioinformatics tools and alternative analytical approaches.

Overall, our project found that both pipelines supported the original biological interpretation, identifying 242 and 229 differentially expressed genes, respectively, compared with the 234 originally reported. Although only 147 genes were shared between pipelines, all agreed in expression direction, highlighting the influence of analytical choices on gene-level reproducibility.

---
## Table of Contents
- [File Tree](#repository-file-tree)
- [Using the Environments](#using-the-environments)
- [Version Control](#version-control)
- [Running the Scripts](#running-the-scripts)
- [Reproducibility Reflection](#reproducibility-reflection)
- [Sources & References](#sources--references)
- [Author Contributions](#author-contributions)
---

## **Repository File Tree:**

```text
yeast-isobutanol-rnaseq-repro/
├── data/
│   ├── modern-pipeline/
│   │   ├── processed_data/
│   │   │   ├── comparison/                                   -> our results vs the paper's, per gene
│   │   │   ├── counts/                                       -> featureCounts matrix + gene annotation
│   │   │   ├── deseq2/                                       -> DE tables for each comparison + summary.tsv
│   │   │   └── go/                                           -> GO enrichment tables + pathway gene sets
│   │   ├── qc/                                               -> FastQC, fastp, STAR logs, MultiQC report
│   │   └── raw_data/
│   │       ├── E-MTAB-8175_samples.tsv                       -> sample sheet (runs, strain, condition, MD5s)
│   │       ├── Summary_of_RNA-seq_analysis_of_duplicates.txt -> authors' Cuffdiff results (ArrayExpress)
│   │       └── fastq/                                        -> raw FASTQs (downloaded by 1_download.sh, not on GitHub)
│   └── paper_pipeline/
│       └── logs/                                             -> execution logs
├── env/                                                      -> Environments created to recreate the paper (Conda env)
│   ├── paper_pipeline/
│   │   ├── cufflinks.yml
│   │   ├── pass2.yml
│   │   ├── picard.yml
│   │   ├── qc.yml
│   │   ├── rseqc.yml
│   │   ├── samtools.yml
│   │   └── tophat.yml
│   ├── modern_environment.yml
│   └── README.md
├── figures/
│   └── modern_pipeline/                                      -> figures 1-12 from modern pipeline
├── renv/                                                     -> Contains the R environment and README.md on how to use (R env)
│   ├── .gitignore
│   ├── README.md
│   ├── activate.R
│   └── settings.json
├── scripts/
│   ├── modern_pipeline/
│   │   ├── 0_reference.sh                                    -> reference genome + annotation
│   │   ├── 1_download.sh                                     -> download FASTQs from ENA
│   │   ├── 2_qc_trim.sh                                      -> FastQC + fastp
│   │   ├── 3_star_align.sh                                   -> STAR alignment
│   │   ├── 4_featurecounts.sh                                -> counts per gene
│   │   ├── 5_deseq2.R                                        -> differential expression
│   │   ├── 6_figures.R                                       -> PCA, volcano plots, heatmaps
│   │   ├── 7_go.py                                           -> GO enrichment
│   │   ├── 8_compare_with_paper.py                           -> comparison with the authors' results
│   │   ├── README.md                                         -> modern_pipeline explained
│   │   └── run_all.slurm                                     -> whole pipeline as one HPC job
│   ├── paper_pipeline/
│   │   ├── 01_download_raw_reads.sh                          -> download raw FASTQs
│   │   ├── 02_qc.sh                                          -> quality control of raw reads
│   │   ├── 03_reference.sh                                   -> reference genome + annotation
│   │   ├── 04_tophat.sh                                      -> TopHat alignment
│   │   ├── 04_tophat_sbatch.sh                               -> submit TopHat alignment as an HPC job
│   │   ├── 05_rrna_check.sh                                  -> check rRNA contamination
│   │   ├── 06_strandedness.sh                                -> determine library strandedness
│   │   ├── 07_picard.sh                                      -> identify PCR duplicates
│   │   ├── 08_cufflinks.sh                                   -> transcript assembly + expression quantification
│   │   ├── 09_cuffdiff.sh                                    -> differential expression
│   │   ├── 09b_cuffdiff_nodedup.sh                           -> differential expression without duplicate removal
│   │   ├── 10_star.sh                                        -> STAR alignment
│   │   ├── 11_featurecounts.sh                               -> counts per gene
│   │   ├── install_cufflinks_sbatch.sh                       -> install Cufflinks on HPC
│   │   ├── install_pass2_sbatch.sh                           -> install pass2 environment on HPC
│   │   ├── install_picard_sbatch.sh                          -> install Picard on HPC
│   │   └── install_rseqc_sbatch.sh                           -> install RSeQC on HPC
│   ├── Compiled_Pipeline.Rmd                                 -> R markdown for both pipelines
│   ├── Modern_Pipeline.Rmd                                   -> R markdown: DESeq2, figures, GO, comparison with paper
│   ├── Modern_Pipeline.html                                  
│   ├── paper_pipeline.Rmd                                    -> R markdown: reproduction of the authors' original analysis pipeline
│   └── references.bib
├── .Rprofile
├── .gitignore
├── README.md
├── paper.pdf
└── renv.lock
```

## Using the Environments

Instruction on how to use the conda and R environments we created to follow FAIR principles for reproducibility can be found in the `README.md` files within the `env/` and `renv/` folders.

## Version Control

### Software, packages and statistical methods used in the original study

| Software / Resource | Version | Purpose and methodology |
|---|---|---|
| [*S. cerevisiae* reference genome](https://downloads.yeastgenome.org/sequence/S288C_reference/genome_releases) | R64-1-1 | Reference genome sequence of strain S288c obtained from the *Saccharomyces* Genome Database (SGD). |
| [GO Term Finder](https://www.yeastgenome.org/goTermFinder) | Not reported | Gene Ontology (GO) term enrichment analysis. |
| [TopHat](http://ccb.jhu.edu/software/tophat/index.shtml) | 2.0.9 | Alignment of RNA-seq reads to the *S. cerevisiae* reference genome. |
| [PicardTools](http://broadinstitute.github.io/picard) | 1.105 | Sorting of mapped reads and removal of PCR duplicates. |
| [Cufflinks](https://github.com/cole-trapnell-lab/cufflinks) | 2.2.1 | Transcript quantification in FPKM (fragments per kilobase of transcript per million fragments mapped). Reads mapping to rRNA, tRNA and non-coding RNA were excluded to improve the robustness of differential expression estimates. |
| [Cuffdiff](https://cole-trapnell-lab.github.io/cufflinks/cuffdiff) | 2.2.1 | Dataset normalisation, fold change calculation and statistical significance testing using two independent biological replicates. A pseudocount of 1 was added to all FPKM values to avoid infinite fold changes. Adjusted values were log₂-transformed, and gene-wise Z-scores were calculated relative to the log₂ FPKM of the WT strain grown without isobutanol. |
| Microsoft Excel and Cluster 3.0 | Excel: Not reported<br>Cluster: 3.0 | Hierarchical clustering of Z-scores using Cluster 3.0 and heatmap generation using Excel. Deletion mutant screen heatmaps used sorted tolerance factor data, with WT data positioned in the leftmost column. |
| R, Bioconductor and EnhancedVolcano | Not reported | Volcano plot generation using data from two independent experiments. Each point represents a gene, with mean log₂ fold change (x-axis) and −log₁₀ *p*-value (y-axis). Dashed lines indicate significance thresholds of \|log₂ fold change\| > 1 and *p* = 0.05. |
| Two-tailed Student's *t*-test | N/A | Evaluation of statistical significance. Error bars represent the standard error of the mean (SEM) of three, four or six independent experiments. |

### Software and resources used in our RNA-seq analysis
We analysed the same eight *Saccharomyces cerevisiae* libraries using two pipelines. The first reconstructed the workflow of [Kuroda et al. (2019)](https://doi.org/10.1016/j.cels.2019.10.006) as closely as possible. The second tested whether the findings held with newer software. We ran the modern workflow first on the same untrimmed reads and annotation for direct comparison, then with trimming, updated annotation and stricter statistical criteria.

Versions below come from the project scripts, logs, notebooks and methods draft. NR means the exact version was not recorded for that run. Lockfile identifies a version saved for restoring the R project using the `renv`.

#### Shared data and computing environment

| Software / Resource | Version | Purpose and methodology |
|---|---|---|
| [ArrayExpress](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-8175) / [European Nucleotide Archive](https://www.ebi.ac.uk/ena/browser/view/PRJEB33652) | E-MTAB-8175 / PRJEB33652 | Eight paired-end RNA-seq libraries (2 × 75 bp). Wild-type BY4741 and *gln3Δ* were grown with or without 1.3% isobutanol, with two biological replicates per group. |
| [*S. cerevisiae* reference genome](https://downloads.yeastgenome.org/sequence/S288C_reference/genome_releases) | S288C R64-1-1 | Both pipelines used the same genome assembly. The annotation releases are listed below. |
| King's College London CREATE HPC, Bash and Slurm | NR | Shell scripts and scheduled jobs handled read processing and alignment on the cluster. |
| [Conda](env/README.md) | 25.11.1 | Managed separate environments for the reconstruction and untrimmed comparison, and a single environment for the main modern workflow. |
| [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) | 0.13.0 | Assessed base quality, adapter content and overrepresented sequences in the raw FASTQ files. |
| [MultiQC](https://multiqc.info/) | Reconstruction 1.35<br>Modern 1.25.2 | Combined quality reports across samples. The saved modern report records the full version corresponding to the Conda specification of 1.25. |

#### Pipeline 1 — Reconstruction of the published workflow (Pass 1)

| Software / Resource | Version | Purpose and methodology |
|---|---|---|
| [SGD annotation via Ensembl](https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/000/146/045/2/community/2018_10/) | 2018_10 | Supplied the FASTA and GTF files for both untrimmed analyses. The paper did not specify the annotation release. |
| [TopHat](http://ccb.jhu.edu/software/tophat/index.shtml) and [Bowtie 2](https://bowtie-bio.sourceforge.net/bowtie2/) | TopHat 2.0.13<br>Bowtie 2 2.2.5 | Built the genome index and aligned untrimmed paired reads using the GTF annotation. TopHat 2.0.13 replaced the unavailable published version 2.0.9. |
| [SAMtools](https://www.htslib.org/) | NR | Indexed BAM files and counted alignments overlapping annotated ribosomal RNA regions to assess rRNA carry-over. |
| [UCSC utilities](scripts/paper_pipeline/06_strandedness.sh) and [RSeQC](https://rseqc.sourceforge.net/) | gtfToGenePred 502<br>genePredToBed 502<br>RSeQC 5.0.6 | Converted GTF annotations to BED and used `infer_experiment.py` on one library per strain. The observed orientation supported reverse-stranded analysis (`fr-firststrand`). |
| [Picard MarkDuplicates](https://broadinstitute.github.io/picard/) | 1.126 | Removed positional duplicates before quantification. Version 1.126 replaced the published 1.105. A sensitivity analysis repeated Cuffdiff with duplicates retained. |
| [Cufflinks](https://github.com/cole-trapnell-lab/cufflinks) | 2.2.1 | Estimated expression in fragments per kilobase of transcript per million mapped fragments (FPKM). A GTF mask excluded features annotated as rRNA, tRNA or ncRNA. |
| [Cuffdiff](https://cole-trapnell-lab.github.io/cufflinks/cuffdiff/) | 2.2.1 | Tested differential expression between exposed *gln3Δ* and exposed wild type. We retained tests with status `OK` and applied nominal *p* < 0.05 and \|log₂ fold change\| > 1. A sensitivity analysis used *q* < 0.05. |
| [R analysis and plotting](scripts/paper_pipeline.Rmd) | R 4.5.2 (methods draft)<br>Package versions NR for this run | EnhancedVolcano and ggplot2 produced volcano plots. Infinite fold changes were capped at ±10 for display only. pheatmap displayed gene-wise Z-scores calculated from log₂(FPKM + 1) across all eight libraries. |

#### Pipeline 2 — Modern reanalysis
The untrimmed comparison (Pass 2) kept the reconstruction's input reads, annotation and nominal thresholds. The main modern analysis used trimmed reads and protein-coding genes. Both retained duplicates and required at least ten counts per gene across all eight libraries.

| Software / Resource | Version | Purpose and methodology |
|---|---|---|
| [Ensembl genome and annotation](https://ftp.ensembl.org/pub/release-113/) | Release 113 | Supplied the R64-1-1 FASTA and GTF for the main modern analysis. Pass 2 used the SGD 2018_10 files above. |
| [fastp](https://github.com/OpenGene/fastp) | 1.4.0 | Detected paired-end adapters, trimmed reads and discarded reads shorter than 36 bp in the main modern analysis. |
| [STAR](https://github.com/alexdobin/STAR) | Pass 2 2.7.10b<br>Main 2.7.11b | Performed splice-aware alignment. The main workflow used a genome index adjusted for yeast and a maximum intron length of 5 kb. |
| [SAMtools](https://www.htslib.org/) | Pass 2 environment 1.25<br>Main 1.24 | Indexed coordinate-sorted BAM files in the main workflow. The Pass 2 version comes from its installation log. |
| [featureCounts (Subread)](https://subread.sourceforge.net/) | 2.1.1 | Counted paired fragments per gene in reverse-stranded mode (`-s 2`). The main workflow additionally required both mates to align (`-B`) and at least one mate to have MAPQ ≥ 10 (`-Q 10`). |
| [R](https://www.r-project.org/) and [DESeq2](https://bioconductor.org/packages/DESeq2/) | Pass 2 R 4.5.2, DESeq2 1.50.2 (methods draft)<br>Main R 4.4.3, DESeq2 1.46.0 | Normalised counts and tested differential expression. Pass 2 used the same nominal thresholds as Pass 1. The main analysis tested four pairwise contrasts and a strain-by-treatment interaction using Benjamini–Hochberg adjusted *p* < 0.05 and an absolute log₂ effect > 1. |
| [apeglm](https://bioconductor.org/packages/apeglm/) | 1.28.0 | Produced shrunken log₂ fold changes for the main pairwise comparisons. The significance criteria used the original, unshrunk estimates. |
| [EnhancedVolcano](https://bioconductor.org/packages/EnhancedVolcano/) and [pheatmap](https://cran.r-project.org/package=pheatmap) | EnhancedVolcano 1.24.0<br>pheatmap 1.0.13 | Plotted differential expression, sample distances and pathway heatmaps. Pathway heatmaps used log₂-transformed normalised counts centred on untreated wild type. |
| [ggplot2](https://ggplot2.tidyverse.org/) and [ggrepel](https://cran.r-project.org/package=ggrepel) | ggplot2 4.0.5<br>ggrepel 0.9.8 | Plotted principal components for the 500 most variable genes after variance stabilisation and labelled individual samples. |
| [tidyverse](https://www.tidyverse.org/) and [data.table](https://cran.r-project.org/package=data.table) | tidyverse 2.0.0<br>data.table NR | Managed sample metadata, count matrices and differential expression tables in the R notebook and standalone scripts. |
| [GOATOOLS](https://github.com/tanghaibao/goatools) and [Gene Ontology](https://geneontology.org/) | GOATOOLS 1.6.11<br>GO and SGD annotation dates NR | Tested biological process enrichment separately for upregulated and downregulated genes using Fisher's exact test and Benjamini–Hochberg correction. Each background comprised genes with an adjusted *p* value for that contrast. |
| [Python comparison script](scripts/modern_pipeline/8_compare_with_paper.py) | Python ≥3.10 (environment requirement)<br>NumPy, SciPy and Matplotlib NR | Matched gene identifiers to the deposited Cuffdiff results, calculated Spearman correlations and plotted agreement in fold changes. |

#### R project, notebooks and reproducibility

| Software / Resource | Version | Purpose and methodology |
|---|---|---|
| [R](https://www.r-project.org/) | 4.6.2 (2026-10-29 ucrt)<br>"Diversified Portfolio" | Programming environment used for project development and integration of the reproducible analysis notebooks. |
| [RStudio](https://posit.co/products/open-source/rstudio/) and [renv](renv.lock) | RStudio 2026.12.1 build 304<br>renv 1.3.1 | Managed the shared R project and recorded its package environment for restoration. |
| [R and Bioconductor project snapshot](renv.lock) | R 4.6.2<br>Bioconductor 3.24<br>DESeq2 1.54.2<br>EnhancedVolcano 1.32.0 | These versions describe the saved project environment. The individual analyses above used different R and package versions. |
| [eulerr](https://cran.r-project.org/package=eulerr) and [readxl](https://readxl.tidyverse.org/) | eulerr 8.4.3 (lockfile)<br>readxl NR | Visualised overlap between gene lists and imported the published supplementary spreadsheet for the notebook comparison. |
| [knitr](https://yihui.org/knitr/) and [rmarkdown](https://rmarkdown.rstudio.com/) | knitr 1.52<br>rmarkdown 2.32 | Rendered the analysis notebooks, figures and summary tables. |

> **Reproducibility notes.** See the [Conda setup instructions](env/README.md) and the [R env setup instructions](renv/README.md) to reproduce our workflow and restore the environments used in this report. Please also see [Pass 1 and Pass 2 notebook](scripts/paper_pipeline.Rmd), [installation and run logs](data/paper_pipeline/logs/), [modern environment](env/modern_environment.ym) and [modern notebook with session information](scripts/Modern_Pipeline.html).
>
> Some Conda dependencies have no exact version constraint. The [modern R notebook](scripts/Modern_Pipeline.Rmd) also contains an optional enrichment analysis using clusterProfiler and org.Sc.sgd.db. The reported pathway tables were generated by the [GOATOOLS script](scripts/modern_pipeline/7_go.py).

## Running the Scripts

For further information on running each of our pipelines and results, please refer to the markdown documents found within the `scripts/` directory. 

We highly recommend to restore our envirnments used for this project prior to running any scripts. More information on this can be found in the [Conda env README](env/README.md) and the [R env README](renv/README.md) documents.

## Reproducibility Reflection

Technical reproduction was achievable, although incomplete reporting of library strandedness and alignment parameters required several assumptions. The original TopHat and Picard versions were unavailable, requiring substitutions. We documented these changes to support future reproduction.

The reconstructed and modern pipelines identified 242 and 229 differentially expressed genes, respectively, compared with the 234 originally reported. Although only 147 genes were shared between pipelines, all agreed in expression direction. The modern analysis also supported the original interpretation of a reduced nitrogen starvation response in *gln3Δ*. However, applying multiple-testing correction reduced the number of significant genes from 216 to 66 in the filtered modern analysis.

Overall, the biological conclusions were broadly reproducible, although individual gene-level findings remained sensitive to methodological choices, including software selections, and statistical thresholds.

## Sources & References

Reference: Kuroda, K., Hammer, S. K., Watanabe, Y., Montaño López, J., et al. Critical Roles of the Pentose Phosphate Pathway and GLN3 in Isobutanol-Specific Tolerance in Yeast. Cell Systems 9, p. 534-547.e5 (2019) [https://doi.org/10.1016/j.cels.2019.10.006](https://www.sciencedirect.com/science/article/pii/S2405471219303825?via%3Dihub#appsec2).

Data: ArrayExpress [E-MTAB-8175](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-8175), ENA PRJEB33652, runs ERR3450094–ERR3450101.

## Author Contributions

> TBD
>
> Contributors:
> - Laura Santos Casas
> - Afnan Amaireh
> - Luxjan Ketheeswaran

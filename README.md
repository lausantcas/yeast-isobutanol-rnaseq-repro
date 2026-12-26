# RNA-seq Reproducibility Analysis: Isobutanol Tolerance in Yeast (*Saccharomyces cerevisiae*)

Isobutanol and other branched-chain alcohols are promising biofuels and gasoline substitutes, offering higher energy density, lower volatility, and strong compatibility with existing fuel infrastructure. 
*Saccharomyces cerevisiae* is an attractive candidate for producing these biofuels as it is easy to genetically engineer, immune to phage contamination, and already present in most large-scale bioethanol production processes, which would make industrial transition faster and simpler.
However, alcohol toxicity remains the major challenge, as while ethanol is known to disrupt cell membranes, ethanol tolerance cannot be used as an accurate predictor of the tolerance to isobutanol or other higher alcohols.

This collaborative repository reproduces the NGS analysis by Kuroda et al.'s paper which investigated how *S. cerevisiae* tolerates isobutanol. 

Our project aims to:
* Rebuild the workflow independently using clearly annotated, reproducible code.
* Present the findings in a structured scientific write-up supported by figures.
* Evaluate reproducibility across both technical implementation and scientific conclusions.

---
## Table of Contents
- [File Tree](#file-tree)
- [Using the Environments](#using-the-environments)
- [Version Control](#version-control)
- [Running the Scripts](#running-the-scripts)
- [Reproducibility Reflection](#reproducibility-reflection)
- [Sources & References](#sources-&-references)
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

**Software, Packages, and Data versions used:**

**By the paper:**
- *S. cerevisiae* (strain S288c) reference genome sequence (version R64-1-1, *Saccharomyces* Genome Database)
> [source link from paper](https://downloads.yeastgenome.org/sequence/S288C_reference/genome_releases)

- GO Term Finder
> Used for GO term enrichment analysis  
> [source link from paper](https://www.yeastgenome.org/goTermFinder)

- TopHat (Version 2.0.9)
> For sequence mapping RNA-seq reads to reference *S. cerevisiae*.  
> [source link from paper](http://ccb.jhu.edu/software/tophat/index.shtml)

- PicardTools (Version 1.105)
> Used to sort the mapped reads and remove PCR duplicates.  
> [source link from paper](http://broadinstitute.github.io/picard)

- Cufflinks (Version 2.2.1)
> Transcript quantification (reported as FPKM, ie. fragments per kilobase of transcript per million fragments mapped) from RNA-seq data.  
> Reads mapping to rRNA, tRNA and non-coding RNA excluded from quantification to improve robustness of estimation of differential expression.  
> [source link from paper](https://github.com/cole-trapnell-lab/cufflinks)

- Cuffdiff (Version 2.2.1)
> Used to normalise datasets and calculate the fold changes and their statistical significance of two independent biological replicates.  
> To avoid infinite fold changes, a value of one was added to all FPKM values.
> Adjusted FPKM values were then log2 transformed, and row Z-scores for each gene were calculated relative to the log2 FPKM of each gene in the WT strain grown without isobutanol.  
> [source link from paper](https://cole-trapnell-lab.github.io/cufflinks/cuffdiff)

- Microsoft Excel and Cluster3.0
> Heatmaps from hierarchically clustered Z-scores by Cluster3.0 generated then by Excel.  
> For analysis of data from deletion mutant screens, these used sorted tolerance factor data. Data of the WT strain was attached to the left end of the heatmaps.

- R and packages Bioconductor and EnhancedVolcano
> No version given. Used to generate the volcano plots.  
> Each point in volcano plot represents one gene whose position is determined by the average log2 fold change (x-axis) and -log10 p-value (y-axis) from two independent experiments.  
> Dashed lines on their original plots indicate cutoffs where |log2 fold change| > 1 and the p-value 0.05.

- Statistical significance evaluated using a two-tailed Student's *t*-test.
> Error bars in original plots represent the SEM of three, four, or six independent experiments.

<br>

**By us:**
- R version 4.6.2 (2026-10-29 ucrt) -- "Diversified Portfolio"
- RStudio version 2026.12.1 Build 304, "Parrot Balsam" Release (fd16f5e3, 2026-12-18) for windows

R packages:
- renv (1.3.1)

## Running the Scripts

> *how to run the scripts, any special indications on any steps, ie what is necessary to be able follow our methods/run our code/achieve our results*

## REPORT (⚠️ Remove section prior to submission)

[Google Doc for shared report](https://docs.google.com/document/d/1iY1QWf-1SFYnNYGgdLH9CvkblF6jkeuuISCY3d2gN2E/edit?usp=sharing)
Request access to edit :)

## Reproducibility Reflection

> any changes we had to make, how reproducible the results really were, was the information in the publication sufficient?

## Sources & References

[Link to paper](https://www.sciencedirect.com/science/article/pii/S2405471219303825?via%3Dihub#appsec2)

[Data source for RNA-seq generate by paper](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-8175)

Reference: Kuroda, K., Hammer, S. K., Watanabe, Y., Montaño López, J., et al. Critical Roles of the Pentose Phosphate Pathway and GLN3 in Isobutanol-Specific Tolerance in Yeast. Cell Systems 9, p. 534-547.e5 (2019) https://doi.org/10.1016/j.cels.2019.10.006.

## Author Contributions

> TBD
>
> Contributors:
> - Laura Santos Casas
> - Afnan Amaireh
> - Luxjan Ketheeswaran

# Modern Pipeline: RNA-seq Reproducibility Analysis of Kuroda et al. (2019)

This part of the project re-analyses the E-MTAB-8175 RNA-seq data with a current workflow (fastp → STAR → featureCounts → DESeq2), alongside the group's reproduction using the paper's original tools (TopHat → Cufflinks → Cuffdiff). The results are compared gene by gene with the authors' own Cuffdiff output, which they deposited with ArrayExpress.

## Table of Contents
- File Tree
- Using the Environments
- Version Control
- Running the Scripts
- Results
- Reproducibility Reflection
- Sources & References
- Author Contributions

## File Tree:
```
yeast-isobutanol-rnaseq-repro/
├── data/
│   ├── raw_data/
│   │   ├── E-MTAB-8175_samples.tsv                     -> sample sheet (runs, strain, condition, MD5s)
│   │   ├── Summary_of_RNA-seq_analysis_of_duplicates.txt -> authors' Cuffdiff results (ArrayExpress)
│   │   └── fastq/                                      -> raw FASTQs (downloaded by 1_download.sh, not on GitHub)
│   ├── processed_data/
│   │   ├── counts/                                     -> featureCounts matrix + gene annotation
│   │   ├── deseq2/                                     -> DE tables for each comparison + summary.tsv
│   │   ├── go/                                         -> GO enrichment tables + pathway gene sets
│   │   └── comparison/                                 -> our results vs the paper's, per gene
│   └── qc/                                             -> FastQC, fastp, STAR logs, MultiQC report
├── figures/
│   └── modern_pipeline/                                -> figures 1-12 from this pipeline
├── scripts/
│   ├── Modern_Pipeline.Rmd                             -> R notebook: DESeq2, figures, GO, comparison with paper
│   ├── Modern_Pipeline.html                            -> knitted notebook
│   └── modern_pipeline/
│       ├── 0_reference.sh                              -> reference genome + annotation
│       ├── 1_download.sh                               -> download FASTQs from ENA
│       ├── 2_qc_trim.sh                                -> FastQC + fastp
│       ├── 3_star_align.sh                             -> STAR alignment
│       ├── 4_featurecounts.sh                          -> counts per gene
│       ├── 5_deseq2.R                                  -> differential expression
│       ├── 6_figures.R                                 -> PCA, volcano plots, heatmaps
│       ├── 7_go.py                                     -> GO enrichment
│       ├── 8_compare_with_paper.py                     -> comparison with the authors' results
│       ├── run_all.slurm                               -> whole pipeline as one HPC job
│       └── README.md                                   -> this file
└── env/
    └── modern_environment.yml                          -> conda environment for this pipeline
```

## Using the Environments

The command-line tools and R/Python packages are pinned in `env/modern_environment.yml`:

```
conda env create -f env/modern_environment.yml
conda activate emtab8175
```

To run only the R notebook, the packages can be installed in R instead (see the "Install packages" chunk in `Modern_Pipeline.Rmd`).

## Version Control

Software, packages and data versions used in this pipeline:

| Step | Paper | This pipeline |
|---|---|---|
| Reference | S288C R64-1-1 (SGD) | S288C R64-1-1, Ensembl release 113 |
| QC / trimming | not reported | FastQC 0.13.0, fastp 1.4.0 |
| Alignment | TopHat 2.0.9, PicardTools 1.105 | STAR 2.7.11b, SAMtools 1.24 |
| Quantification | Cufflinks 2.2.1 (FPKM) | featureCounts (Subread 2.1.1), reverse-stranded |
| Differential expression | Cuffdiff 2.2.1, raw p < 0.05 | DESeq2 1.46.0 + apeglm 1.28.0, FDR < 0.05 |
| Plots | EnhancedVolcano, Cluster3.0 + Excel | EnhancedVolcano 1.24.0, pheatmap 1.0.13 |
| GO enrichment | GO Term Finder | goatools 1.6.11 / clusterProfiler |
| R | not given | R 4.4.3 |

## Running the Scripts

Run everything from the repository root.

On an HPC (e.g. King's CREATE):
```
sbatch scripts/modern_pipeline/run_all.slurm
```

Step by step:
```
bash scripts/modern_pipeline/0_reference.sh
bash scripts/modern_pipeline/1_download.sh
bash scripts/modern_pipeline/2_qc_trim.sh
bash scripts/modern_pipeline/3_star_align.sh
bash scripts/modern_pipeline/4_featurecounts.sh
```
Then open `scripts/Modern_Pipeline.Rmd` in RStudio and knit it. It starts from `data/processed_data/counts/featureCounts.txt`, so it can be run without repeating the alignment.

Notes:
- The raw FASTQs (~1.6 GB), reference files, BAMs and trimmed reads are not on GitHub. The scripts download or recreate them.
- About 72–92% of reads are rRNA, so only 86k–584k fragments per sample are counted on genes (see Results).

## Results

#### 1. Data quality: mostly ribosomal RNA
Only **7–26% of reads map uniquely** (STAR); **72–92% multi-map**, almost all to the rDNA repeat on chromosome XII. For example, 84% of ERR3450095's alignments fall in XII:451–469 kb. The libraries were made from total RNA without rRNA depletion, which is why the authors excluded rRNA reads. After counting, each sample has **86k–584k fragments on genes**. That is low depth, especially for *gln3Δ* + isobutanol rep 1 (ERR3450096, 86k), which is also the outlier on PC2 of the PCA.

| Sample | Run | Read pairs | Unique % | Fragments counted |
|---|---|---|---|---|
| gln3_ctrl_1 | ERR3450094 | 2.97 M | 18.2 | 505,508 |
| gln3_ctrl_2 | ERR3450095 | 2.09 M | 13.4 | 262,283 |
| gln3_iBuOH_1 | ERR3450096 | 1.29 M | 7.5 | 86,361 |
| gln3_iBuOH_2 | ERR3450097 | 3.64 M | 11.6 | 390,616 |
| WT_ctrl_1 | ERR3450098 | 1.36 M | 16.5 | 211,662 |
| WT_ctrl_2 | ERR3450099 | 2.41 M | 25.8 | 584,081 |
| WT_iBuOH_1 | ERR3450100 | 1.63 M | 12.3 | 184,501 |
| WT_iBuOH_2 | ERR3450101 | 1.51 M | 17.6 | 244,240 |

The PCA (`figures/modern_pipeline/1_PCA.png`) separates samples by isobutanol on PC1 (54% of variance), as expected.

#### 2. DE gene counts: reproduced
The paper's headline is **234 genes** changed in *gln3Δ* vs WT under isobutanol. The authors' own table gives exactly 234 with raw p < 0.05 and |log2FC| > 1, confirming this was their rule.

| Comparison | Paper, raw p | Ours, raw p | Paper, FDR | Ours, FDR | Spearman ρ of log2FC |
|---|---|---|---|---|---|
| A WT: isobutanol vs control (Fig 5A) | 606 | 658 | 202 | 348 | 0.83 |
| **B *gln3Δ* vs WT, isobutanol (Fig 5B)** | **234** | **216** | **64** | **66** | 0.76 |
| C *gln3Δ*: isobutanol vs control (S7A) | 338 | 361 | 109 | 151 | 0.80 |
| D *gln3Δ* vs WT, control (S7B) | 187 | 180 | 38 | 8 | 0.79 |

All DE tests use |log2FC| > 1. "FDR" = Benjamini–Hochberg adjusted p < 0.05. The paper's FDR numbers come from the adjusted p-values in its own deposited table. Of the paper's FDR-significant genes we recover 94% (A), 71% (B), 85% (C) and 9% (D). See `data/processed_data/comparison/` and `figures/modern_pipeline/12_log2FC_ours_vs_paper.png`.

**Key point for discussion:** with FDR correction, the paper's own data supports only **64**, not 234, genes for comparison B. About 70% of the headline number would not survive multiple-testing correction across ~6,500 tests. Comparison D (*gln3Δ* vs WT without isobutanol) is the least robust: it drops to 8 genes with DESeq2 at FDR < 0.05.

#### 3. Biology: the main claims hold
- **WT + isobutanol induces amino acid biosynthesis** (GO:0008652; 24 of the 112 up genes; FDR 1.5×10⁻¹³) **and represses glycolysis** (GO:0006096; FDR 1.9×10⁻⁶). This matches Fig 5A and S6.
- **Deleting *GLN3* blunts this response.** Amino acid biosynthesis is the top down-regulated class in *gln3Δ* vs WT under isobutanol (22 of 53 genes; FDR 4.6×10⁻²⁰). The most affected genes include classic GCN4 targets: *ARG1*, *ASN1*, *HIS4*, *ARG5,6*, *SNZ1*, *MUP1*, *MUP3*. Glycolytic genes (*TDH1*, *TDH2*, *ENO1*/*ENO2*) are relatively up. This matches Fig 5B and the paper's GLN3/GCN4 nitrogen-starvation model.
- The **interaction test** finds 13 genes whose isobutanol response differs between strains (FDR < 0.05, |log2FC| > 1), led by *PDC5*, *MUP1*, *ZPS1*, *TDH1*, *ENO1* and *MET2*.
- Heatmaps (`7`–`11` in `figures/modern_pipeline/`) show amino acid biosynthesis genes strongly induced in WT + isobutanol and much less so in *gln3Δ* + isobutanol.

#### 4. Differences from the paper's methods section
- Read length (75 bp, paired-end) matches the methods section.
- The library is **reverse-stranded** (dUTP): featureCounts assigns 262k fragments with `-s 2` vs 21k with `-s 1`.
- The paper does not say which significance column it used. Its numbers only match raw p-values.


## Reproducibility Reflection

- **Data access:** the raw data and the authors' processed results were both available from ArrayExpress/ENA, which made a gene-by-gene comparison possible.
- **Methods section:** it gave tool versions but left out key details. The library strandedness and the significance column used (raw p vs adjusted p) are not given; the reported numbers only match raw p-values.
- **Results:** the main biological conclusions reproduce with modern tools. The exact gene lists overlap moderately (Spearman ρ 0.76–0.83 for log2 fold changes), as expected with n = 2 and low counts.

### Limitations
- n = 2 per group, low effective depth because of rRNA, and one weak sample (ERR3450096).
- The paper marked GCN4 targets in Fig 5B. Here GO amino acid biosynthesis genes are marked instead, as the paper's exact GCN4 target list was not available.
- The pathway heatmaps use GO gene sets, which may differ slightly from the paper's hand-picked genes.
- `GenomeInfoDbData` was installed as a placeholder in the build environment because it could not be downloaded. It does not affect DESeq2 results.


## Sources & References

Kuroda, K., Hammer, S. K., Watanabe, Y., Montaño López, J., et al. Critical Roles of the Pentose Phosphate Pathway and GLN3 in Isobutanol-Specific Tolerance in Yeast. *Cell Systems* 9, p. 534-547.e5 (2019) https://doi.org/10.1016/j.cels.2019.10.006.

Data: ArrayExpress [E-MTAB-8175](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-8175); ENA PRJEB33652.

## Author Contributions

Modern pipeline: Luxjan Ketheeswaran (with AI assistance for coding).

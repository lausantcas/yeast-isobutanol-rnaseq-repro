# 5_deseq2.R
# Differential expression with DESeq2 for E-MTAB-8175.
#
# Design: 2 strains (WT, gln3) x 2 conditions (ctrl, 1.3% isobutanol), n = 2 each.
# We model the 4 groups (~ group) and extract the paper's comparisons as contrasts:
#   A  WT_iBuOH   vs WT_ctrl      (paper Fig 5A)
#   B  gln3_iBuOH vs WT_iBuOH     (paper Fig 5B, the "234 genes" comparison)
#   C  gln3_iBuOH vs gln3_ctrl    (paper Fig S7A)
#   D  gln3_ctrl  vs WT_ctrl      (paper Fig S7B)
# plus an interaction model (~ strain * condition) asking: does gln3 respond to
# isobutanol differently from WT?
#
# Significance:
#   modern : padj (Benjamini-Hochberg FDR) < 0.05 and |log2FC| > 1
#   paper  : raw p < 0.05 and |log2FC| > 1  (what Cuffdiff + the paper used),
#            reported only so the gene counts can be compared like for like.
#
# Output: data/processed_data/counts/gene_annotation.tsv, data/processed_data/deseq2/*.tsv, data/processed_data/deseq2/dds.rds, data/processed_data/deseq2/summary.tsv

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(data.table)
})

dir.create("data/processed_data/deseq2", recursive = TRUE, showWarnings = FALSE)

# --- Load counts --------------------------------------------------------------
fc <- fread("data/processed_data/counts/featureCounts.txt", skip = 1)
counts <- as.matrix(fc[, -(1:6)])
rownames(counts) <- fc$Geneid
colnames(counts) <- sub("\\.bam$", "", basename(colnames(counts)))   # run IDs

samples <- fread("data/raw_data/E-MTAB-8175_samples.tsv")
samples <- samples[match(colnames(counts), samples$run)]
stopifnot(identical(samples$run, colnames(counts)))
colnames(counts) <- samples$sample

coldata <- data.frame(
  row.names = samples$sample,
  strain    = factor(samples$strain,    levels = c("WT", "gln3")),
  condition = factor(samples$condition, levels = c("ctrl", "iBuOH"))
)
coldata$group <- factor(paste(coldata$strain, coldata$condition, sep = "_"),
                        levels = c("WT_ctrl", "WT_iBuOH", "gln3_ctrl", "gln3_iBuOH"))

# Gene names from the Ensembl GTF (gene_id = systematic name, gene_name = standard name)
gtf <- fread(cmd = "grep -P '\\tgene\\t' data/reference/genes.gtf", header = FALSE, sep = "\t", quote = "")
gene_ids   <- sub('.*gene_id "([^"]+)".*', "\\1", gtf$V9)
gene_names <- ifelse(grepl("gene_name", gtf$V9),
                     sub('.*gene_name "([^"]+)".*', "\\1", gtf$V9), gene_ids)
gene_biotype <- sub('.*gene_biotype "([^"]+)".*', "\\1", gtf$V9)
genes <- data.table(gene_id = gene_ids, gene_name = gene_names, biotype = gene_biotype)
# saved for the R notebook (scripts/Modern_Pipeline.Rmd)
fwrite(genes, "data/processed_data/counts/gene_annotation.tsv", sep = "\t")

# Keep protein-coding genes, as the paper excluded rRNA, tRNA and ncRNA
keep_pc <- rownames(counts) %in% genes[biotype == "protein_coding", gene_id]
counts  <- counts[keep_pc, ]
# Drop genes with almost no reads (fewer than 10 fragments in total)
counts  <- counts[rowSums(counts) >= 10, ]
cat("Genes tested:", nrow(counts), "\n")

# --- Fit ----------------------------------------------------------------------
dds <- DESeqDataSetFromMatrix(counts, coldata, design = ~ group)
dds <- DESeq(dds, quiet = TRUE)
saveRDS(dds, "data/processed_data/deseq2/dds.rds")

vsd <- vst(dds, blind = TRUE)
saveRDS(vsd, "data/processed_data/deseq2/vsd.rds")
fwrite(data.table(gene_id = rownames(dds), counts(dds, normalized = TRUE)),
       "data/processed_data/deseq2/normalized_counts.tsv", sep = "\t")

contrasts <- list(
  A_WT_iBuOH_vs_WT_ctrl     = c("WT_iBuOH",   "WT_ctrl"),
  B_gln3_iBuOH_vs_WT_iBuOH  = c("gln3_iBuOH", "WT_iBuOH"),
  C_gln3_iBuOH_vs_gln3_ctrl = c("gln3_iBuOH", "gln3_ctrl"),
  D_gln3_ctrl_vs_WT_ctrl    = c("gln3_ctrl",  "WT_ctrl")
)

summary_rows <- list()
for (nm in names(contrasts)) {
  num <- contrasts[[nm]][1]; ref <- contrasts[[nm]][2]

  # apeglm shrinkage needs the comparison as a model coefficient, so relevel
  # the group factor to put the reference group first and refit (fast).
  d2 <- dds
  d2$group <- relevel(d2$group, ref = ref)
  d2 <- nbinomWaldTest(estimateDispersions(estimateSizeFactors(d2), quiet = TRUE), quiet = TRUE)
  coef <- paste0("group_", num, "_vs_", ref)

  res    <- results(d2, name = coef, alpha = 0.05)
  shrunk <- lfcShrink(d2, coef = coef, type = "apeglm", quiet = TRUE)

  out <- data.table(gene_id = rownames(res),
                    baseMean = res$baseMean,
                    log2FC = res$log2FoldChange,
                    log2FC_shrunk = shrunk$log2FoldChange,
                    lfcSE = res$lfcSE,
                    pvalue = res$pvalue,
                    padj = res$padj)
  out <- merge(genes[, .(gene_id, gene_name)], out, by = "gene_id", all.y = TRUE)
  out[, sig_modern := !is.na(padj)   & padj   < 0.05 & abs(log2FC) > 1]
  out[, sig_paper  := !is.na(pvalue) & pvalue < 0.05 & abs(log2FC) > 1]
  setorder(out, pvalue)
  fwrite(out, sprintf("data/processed_data/deseq2/%s.tsv", nm), sep = "\t")

  summary_rows[[nm]] <- data.table(
    comparison = nm,
    up_modern   = out[sig_modern == TRUE & log2FC > 0, .N],
    down_modern = out[sig_modern == TRUE & log2FC < 0, .N],
    up_paper    = out[sig_paper  == TRUE & log2FC > 0, .N],
    down_paper  = out[sig_paper  == TRUE & log2FC < 0, .N]
  )
}

# --- Interaction: is the isobutanol response different in gln3? -------------
ddsi <- DESeqDataSetFromMatrix(counts, coldata, design = ~ strain * condition)
ddsi <- DESeq(ddsi, quiet = TRUE)
resi <- results(ddsi, name = "straingln3.conditioniBuOH", alpha = 0.05)
outi <- merge(genes[, .(gene_id, gene_name)],
              data.table(gene_id = rownames(resi), baseMean = resi$baseMean,
                         log2FC_interaction = resi$log2FoldChange,
                         pvalue = resi$pvalue, padj = resi$padj),
              by = "gene_id", all.y = TRUE)
setorder(outi, pvalue)
fwrite(outi, "data/processed_data/deseq2/E_interaction_strain_x_isobutanol.tsv", sep = "\t")
summary_rows[["E"]] <- data.table(
  comparison = "E_interaction_strain_x_isobutanol",
  up_modern   = outi[!is.na(padj) & padj < 0.05 & log2FC_interaction >  1, .N],
  down_modern = outi[!is.na(padj) & padj < 0.05 & log2FC_interaction < -1, .N],
  up_paper = NA, down_paper = NA)

summ <- rbindlist(summary_rows)
summ[, total_modern := up_modern + down_modern]
summ[, total_paper  := up_paper + down_paper]
fwrite(summ, "data/processed_data/deseq2/summary.tsv", sep = "\t")
print(summ)

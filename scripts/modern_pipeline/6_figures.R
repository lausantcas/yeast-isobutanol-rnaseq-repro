# 6_figures.R
# Figures: sample QC (PCA, sample-distance heatmap), volcano plots matching the
# paper's Fig 5A/B and S7A/B, and pathway heatmaps matching Fig S6/S7.
#
# Gene sets come from SGD GO annotations (data/reference/sgd.gaf.gz), including child terms
# via the GO hierarchy, as exported by 7_go.py (data/processed_data/go/gene_sets.tsv).
# The paper marked GCN4 targets in Fig 5B; here we mark amino acid biosynthesis
# genes (GO:0008652), which are the main GCN4-regulated class.

suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(EnhancedVolcano)
})

dir.create("figures/modern_pipeline", recursive = TRUE, showWarnings = FALSE)
vsd <- readRDS("data/processed_data/deseq2/vsd.rds")
dds <- readRDS("data/processed_data/deseq2/dds.rds")
group_cols <- c(WT_ctrl = "#9aa5b1", WT_iBuOH = "#3d5a80",
                gln3_ctrl = "#f2a65a", gln3_iBuOH = "#c0392b")

# --- 1. PCA ---------------------------------------------------------------------
pc <- plotPCA(vsd, intgroup = c("group"), returnData = TRUE, ntop = 500)
pv <- round(100 * attr(pc, "percentVar"))
p <- ggplot(pc, aes(PC1, PC2, colour = group, label = name)) +
  geom_point(size = 3.5) + geom_text_repel(size = 3, show.legend = FALSE) +
  scale_colour_manual(values = group_cols) +
  labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)"),
       title = "PCA of the 500 most variable genes (VST)") +
  theme_bw(base_size = 12)
ggsave("figures/modern_pipeline/1_PCA.png", p, width = 6.5, height = 5, dpi = 200)

# --- 2. Sample-to-sample distances ------------------------------------------------
d <- as.matrix(dist(t(assay(vsd))))
ann <- data.frame(group = vsd$group, row.names = colnames(vsd))
png("figures/modern_pipeline/2_sample_distances.png", width = 1400, height = 1200, res = 200)
pheatmap(d, annotation_col = ann, annotation_colors = list(group = group_cols),
         main = "Euclidean distance between samples (VST)")
dev.off()

# --- 3. Volcano plots ---------------------------------------------------------------
sets <- fread("data/processed_data/go/gene_sets.tsv")      # columns: set, gene_id
aa_genes <- sets[set == "amino_acid_biosynthesis", gene_id]

volcano <- function(file, title, out, mark = NULL) {
  r <- fread(file)
  r <- r[!is.na(padj)]
  shape <- NULL
  if (!is.null(mark)) {
    shape <- ifelse(r$gene_id %in% mark, 17, 16)
    names(shape)[shape == 17] <- "Amino acid biosynthesis (GO:0008652)"
    names(shape)[shape == 16] <- "Other genes"
  }
  p <- EnhancedVolcano(r, lab = r$gene_name, x = "log2FC", y = "padj",
                       pCutoff = 0.05, FCcutoff = 1,
                       title = title, subtitle = "DESeq2, cut-offs: FDR < 0.05 and |log2FC| > 1",
                       ylab = bquote(~-Log[10] ~ "adjusted p"),
                       caption = paste0(nrow(r), " genes; ",
                                        sum(r$padj < 0.05 & abs(r$log2FC) > 1), " significant"),
                       legendLabels = c("NS", "|log2FC| > 1", "FDR < 0.05", "FDR < 0.05 and |log2FC| > 1"),
                       shapeCustom = shape, pointSize = 2, labSize = 3,
                       drawConnectors = TRUE, max.overlaps = 15,
                       legendPosition = "right")
  ggsave(out, p, width = 10, height = 7.5, dpi = 200)
}
volcano("data/processed_data/deseq2/A_WT_iBuOH_vs_WT_ctrl.tsv",
        "Fig 5A: WT + isobutanol vs WT control", "figures/modern_pipeline/3_volcano_5A_WT_iBuOH_vs_ctrl.png")
volcano("data/processed_data/deseq2/B_gln3_iBuOH_vs_WT_iBuOH.tsv",
        "Fig 5B: gln3\u0394 vs WT, both + isobutanol", "figures/modern_pipeline/4_volcano_5B_gln3_vs_WT_iBuOH.png",
        mark = aa_genes)
volcano("data/processed_data/deseq2/C_gln3_iBuOH_vs_gln3_ctrl.tsv",
        "Fig S7A: gln3\u0394 + isobutanol vs gln3\u0394 control", "figures/modern_pipeline/5_volcano_S7A_gln3_iBuOH_vs_ctrl.png")
volcano("data/processed_data/deseq2/D_gln3_ctrl_vs_WT_ctrl.tsv",
        "Fig S7B: gln3\u0394 vs WT, both control", "figures/modern_pipeline/6_volcano_S7B_gln3_vs_WT_ctrl.png")

# --- 4. Pathway heatmaps (as in Fig S6/S7) -----------------------------------------
# Paper: log2(FPKM + 1), then row Z-score relative to WT without isobutanol.
# Here: log2(normalised count + 1), averaged per group, then each gene centred on
# the WT_ctrl mean and divided by its SD across the four group means.
norm <- counts(dds, normalized = TRUE)
lg   <- log2(norm + 1)
grp  <- dds$group
means <- sapply(levels(grp), function(g) rowMeans(lg[, grp == g, drop = FALSE]))
gene_names <- fread("data/processed_data/deseq2/A_WT_iBuOH_vs_WT_ctrl.tsv")[, .(gene_id, gene_name)]

heat <- function(set_name, title, out, max_genes = 60) {
  ids <- intersect(sets[set == set_name, gene_id], rownames(means))
  m <- means[ids, , drop = FALSE]
  m <- m[rowMeans(m) > 3, , drop = FALSE]               # skip barely expressed genes
  if (nrow(m) > max_genes) {                            # keep the most variable
    m <- m[order(-apply(m, 1, sd)), ][1:max_genes, ]
  }
  z <- (m - m[, "WT_ctrl"]) / apply(m, 1, sd)
  rownames(z) <- gene_names$gene_name[match(rownames(z), gene_names$gene_id)]
  png(out, width = 1100, height = 300 + 28 * nrow(z), res = 170)
  pheatmap(z, cluster_cols = FALSE, cluster_rows = TRUE,
           color = colorRampPalette(c("#2166ac", "white", "#b2182b"))(101),
           breaks = seq(-3, 3, length.out = 102),
           main = paste0(title, "\n(Z-score vs WT control, ", nrow(z), " genes)"),
           fontsize_row = 7)
  dev.off()
}
heat("amino_acid_biosynthesis", "Amino acid biosynthesis", "figures/modern_pipeline/7_heatmap_amino_acid_biosynthesis.png")
heat("glycolysis",              "Glycolysis",              "figures/modern_pipeline/8_heatmap_glycolysis.png")
heat("cell_wall",               "Cell wall organisation",  "figures/modern_pipeline/9_heatmap_cell_wall.png")
heat("lipid_biosynthesis",      "Membrane lipid / ergosterol biosynthesis", "figures/modern_pipeline/10_heatmap_lipid_biosynthesis.png")
heat("nitrogen_catabolite",     "Nitrogen utilisation (NCR / allantoin / GABA / proline)",
     "figures/modern_pipeline/11_heatmap_nitrogen_utilisation.png")
cat("Figures written to figures/modern_pipeline\n")

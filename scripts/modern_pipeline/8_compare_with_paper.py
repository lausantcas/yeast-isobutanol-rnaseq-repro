#!/usr/bin/env python3
"""8_compare_with_paper.py - Compare our DESeq2 results with the authors' Cuffdiff results.

The authors deposited their full Cuffdiff output with ArrayExpress
(data/raw_data/Summary_of_RNA-seq_analysis_of_duplicates.txt): FPKM per replicate,
log2 fold change, p-value and adjusted p-value for each comparison.

For each comparison this reports:
  * the number of DE genes under the paper's rule (p < 0.05, |log2FC| > 1) and under
    the FDR rule (padj < 0.05, |log2FC| > 1), for the authors' data and for ours
  * the overlap of the DE gene lists (Jaccard index, and % of paper genes recovered)
  * Spearman correlation of log2 fold changes across all shared genes
  * a scatter plot of our log2FC against the paper's

Outputs: data/processed_data/comparison/summary.tsv, data/processed_data/comparison/<comparison>_merged.tsv,
         figures/modern_pipeline/12_log2FC_ours_vs_paper.png
"""
import csv, os
import numpy as np
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.makedirs("data/processed_data/comparison", exist_ok=True)

rows = list(csv.reader(open("data/raw_data/Summary_of_RNA-seq_analysis_of_duplicates.txt",
                            encoding="latin-1"), delimiter="\t"))[3:]
# Column of each comparison's log2FC in the authors' table (p-value and adj p follow it)
PAPER_COL = {
    "A_WT_iBuOH_vs_WT_ctrl":     29,
    "B_gln3_iBuOH_vs_WT_iBuOH":  17,
    "C_gln3_iBuOH_vs_gln3_ctrl": 25,
    "D_gln3_ctrl_vs_WT_ctrl":    21,
}
TITLE = {
    "A_WT_iBuOH_vs_WT_ctrl":     "A  WT: isobutanol vs control (Fig 5A)",
    "B_gln3_iBuOH_vs_WT_iBuOH":  "B  gln3\u0394 vs WT, isobutanol (Fig 5B)",
    "C_gln3_iBuOH_vs_gln3_ctrl": "C  gln3\u0394: isobutanol vs control (S7A)",
    "D_gln3_ctrl_vs_WT_ctrl":    "D  gln3\u0394 vs WT, control (S7B)",
}

def num(x):
    try:
        return float(x)
    except ValueError:
        return None

summary = []
fig, axes = plt.subplots(2, 2, figsize=(11, 10))
for ax, (comp, col) in zip(axes.flat, PAPER_COL.items()):
    paper = {}
    for r in rows:
        l, p, q = num(r[col]), num(r[col + 1]), num(r[col + 2])
        if l is not None and p is not None:
            paper[r[0]] = (l, p, q if q is not None else 1.0, r[1] or r[0])
    ours = {}
    for r in csv.DictReader(open(f"data/processed_data/deseq2/{comp}.tsv"), delimiter="\t"):
        if r["pvalue"] not in ("", "NA"):
            ours[r["gene_id"]] = (float(r["log2FC"]), float(r["pvalue"]),
                                  float(r["padj"]) if r["padj"] not in ("", "NA") else 1.0)

    def de(d, rule):
        if rule == "paper":
            return {g for g, v in d.items() if v[1] < 0.05 and abs(v[0]) > 1}
        return {g for g, v in d.items() if v[2] < 0.05 and abs(v[0]) > 1}

    shared = sorted(set(paper) & set(ours))
    # Cuffdiff reports log2FC of +/-1.8e308 for on/off genes; keep finite values
    x = np.array([paper[g][0] for g in shared]); y = np.array([ours[g][0] for g in shared])
    ok = np.isfinite(x) & np.isfinite(y) & (np.abs(x) < 20)
    rho = spearmanr(x[ok], y[ok]).statistic

    res = {"comparison": comp, "genes_compared": int(ok.sum()), "spearman_log2FC": round(rho, 3)}
    for rule in ("paper", "fdr"):
        P, O = de(paper, rule) & set(shared), de(ours, rule) & set(shared)
        res[f"paper_DE_{rule}"] = len(de(paper, rule))
        res[f"ours_DE_{rule}"] = len(de(ours, rule))
        res[f"overlap_{rule}"] = len(P & O)
        res[f"pct_paper_recovered_{rule}"] = round(100 * len(P & O) / len(P), 1) if P else None
        res[f"jaccard_{rule}"] = round(len(P & O) / len(P | O), 3) if P | O else None
    summary.append(res)

    with open(f"data/processed_data/comparison/{comp}_merged.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene_id", "gene_name", "paper_log2FC", "paper_p", "paper_padj",
                    "ours_log2FC", "ours_p", "ours_padj"])
        for g in shared:
            w.writerow([g, paper[g][3], *paper[g][:3], *ours[g]])

    # scatter
    Pp = de(paper, "paper")
    colours = np.where([g in Pp for g in np.array(shared)[ok]], "#c0392b", "#9aa5b1")
    ax.scatter(x[ok], y[ok], s=4, c=colours, alpha=0.6, linewidths=0)
    lim = 8
    ax.plot([-lim, lim], [-lim, lim], lw=0.8, c="k", ls="--")
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.axhline(0, lw=0.4, c="grey"); ax.axvline(0, lw=0.4, c="grey")
    ax.set_title(f"{TITLE[comp]}\nSpearman \u03c1 = {rho:.2f}", fontsize=10)
    ax.set_xlabel("Paper log2FC (Cufflinks/Cuffdiff)"); ax.set_ylabel("Our log2FC (STAR/featureCounts/DESeq2)")
fig.text(0.5, 0.005, "Red: DE in the paper (p < 0.05, |log2FC| > 1)", ha="center", fontsize=9)
fig.tight_layout(rect=(0, 0.02, 1, 1))
os.makedirs("figures/modern_pipeline", exist_ok=True)
fig.savefig("figures/modern_pipeline/12_log2FC_ours_vs_paper.png", dpi=180)

with open("data/processed_data/comparison/summary.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(summary[0]), delimiter="\t")
    w.writeheader(); w.writerows(summary)
for s in summary:
    print(s)

#!/usr/bin/env python3
"""7_go.py - GO annotation gene sets and GO enrichment.

1. Builds gene sets for the pathways the paper discusses (data/processed_data/go/gene_sets.tsv),
   each including all child GO terms, so 6_figures.R can draw pathway heatmaps.
2. Runs GO Biological Process enrichment (goatools, Fisher's exact test with
   Benjamini-Hochberg FDR) on the up- and down-regulated genes of each DESeq2
   comparison. The background is every gene tested by DESeq2, not the whole genome,
   which avoids inflated enrichment.

Inputs : data/reference/sgd.gaf.gz (SGD GO annotations), data/reference/go-basic.obo, data/processed_data/deseq2/*.tsv
Outputs: data/processed_data/go/gene_sets.tsv, data/processed_data/go/<comparison>_<up|down>.tsv
"""
import csv, glob, gzip, os, re
from collections import defaultdict

from goatools.obo_parser import GODag
from goatools.go_enrichment import GOEnrichmentStudy

os.makedirs("data/processed_data/go", exist_ok=True)
dag = GODag("data/reference/go-basic.obo", optional_attrs={"relationship"}, prt=None)

# --- Read SGD GAF; map annotations to systematic names (= Ensembl gene IDs) ------
SYS = re.compile(r"^(Y[A-P][LR]\d{3}[WC](-[A-Z])?|Q\d{4}|R\d{4}[WC]?)$")
gene2go = defaultdict(set)
with gzip.open("data/reference/sgd.gaf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("!"):
            continue
        f = line.rstrip("\n").split("\t")
        if "NOT" in f[3] or f[8] != "P":          # Biological Process only, skip NOT
            continue
        names = [f[2]] + f[10].split("|")
        sysname = next((n for n in names if SYS.match(n)), None)
        if sysname and f[4] in dag:
            gene2go[sysname].add(dag[f[4]].id)   # resolve alt IDs

# Propagate annotations up the hierarchy (a gene in a child term counts for its parents)
gene2go_full = {g: set(t for go in gos for t in dag[go].get_all_parents()) | gos
                for g, gos in gene2go.items()}

# --- Pathway gene sets used in the heatmaps --------------------------------------
SETS = {
    "amino_acid_biosynthesis": ["GO:0008652"],              # amino acid biosynthetic process
    "glycolysis":              ["GO:0006096"],              # glycolytic process
    "cell_wall":               ["GO:0031505"],              # fungal-type cell wall organization
    "lipid_biosynthesis":      ["GO:0046467", "GO:0006696"],# membrane lipid + ergosterol biosynthesis
    "nitrogen_catabolite":     ["GO:0019740"],              # nitrogen utilization
}
with open("data/processed_data/go/gene_sets.tsv", "w", newline="") as out:
    w = csv.writer(out, delimiter="\t")
    w.writerow(["set", "gene_id", "go_term"])
    for name, terms in SETS.items():
        for g, gos in sorted(gene2go_full.items()):
            hit = [t for t in terms if t in gos]
            if hit:
                w.writerow([name, g, hit[0]])
        print(f"{name}: {sum(1 for g in gene2go_full if set(terms) & gene2go_full[g])} genes")

# --- Enrichment for each comparison ---------------------------------------------
for path in sorted(glob.glob("data/processed_data/deseq2/[A-D]_*.tsv")):
    comp = os.path.basename(path)[:-4]
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    background = {r["gene_id"] for r in rows if r["padj"] not in ("", "NA")}
    assoc = {g: gene2go[g] for g in background if g in gene2go}
    study = GOEnrichmentStudy(sorted(background), assoc, dag, propagate_counts=True,
                              alpha=0.05, methods=["fdr_bh"], log=None)
    for direction in ("up", "down"):
        sig = {r["gene_id"] for r in rows if r["sig_modern"] == "TRUE"
               and (float(r["log2FC"]) > 0) == (direction == "up")}
        if len(sig) < 5:
            continue
        res = [r for r in study.run_study(sorted(sig), prt=None)
               if r.enrichment == "e" and r.p_fdr_bh < 0.05]
        res.sort(key=lambda r: (r.p_fdr_bh, r.GO))   # ties ordered by GO ID so every run gives the same file
        with open(f"data/processed_data/go/{comp}_{direction}.tsv", "w", newline="") as out:
            w = csv.writer(out, delimiter="\t")
            w.writerow(["GO", "term", "depth", "genes_in_list", "list_size",
                        "genes_in_background", "background_size", "p_uncorrected", "p_fdr_bh", "genes"])
            for r in res:
                w.writerow([r.GO, r.name, r.depth, r.ratio_in_study[0], r.ratio_in_study[1],
                            r.ratio_in_pop[0], r.ratio_in_pop[1],
                            f"{r.p_uncorrected:.3g}", f"{r.p_fdr_bh:.3g}", ",".join(sorted(r.study_items))])
        print(f"{comp} {direction}: {len(sig)} genes, {len(res)} enriched GO BP terms")

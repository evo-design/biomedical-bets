#!/usr/bin/env python3
"""Step 1: the FinnGen release 12 gene-level loss-of-function burden rows for PLEKHH2, C2, VARS1 (VARS) and DHPS.

Streams the public burden file (9 million rows, one core, about two minutes) and keeps every endpoint for the four
genes, then reads which variants make up each gene's mask. Odds ratios are exp(BETA).
Outputs: results/lof_rows.tsv (all endpoints of the four genes), results/lof_targets.tsv (the four headline rows),
results/lof_masks.tsv (variants in each mask), results/manifest_counts.tsv (cases and controls),
results/numbers_01.json (file size, endpoints and genes in the file, and how many genes' masks hold a single variant,
among all masks and among the genes with burden rows).
"""
import gzip
import math

import pandas as pd

from common import CASES, FG, RES, write_json

genes = {c["fg_gene"]: c["gene"] for c in CASES}
rows, n = [], 0
file_phenos, file_genes = set(), set()   # every endpoint and every gene with a burden row in the file
with gzip.open(FG / "finngen_R12_lof.txt.gz", "rt") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    i_id, i_ph = hdr.index("ID"), hdr.index("PHENO")
    for line in f:
        n += 1
        r = line.rstrip("\n").split("\t")
        g = r[i_id].split(".Mask")[0]
        file_phenos.add(r[i_ph])
        file_genes.add(g)
        if g in genes:
            rows.append(r)
print(f"burden rows read: {n:,}; rows kept for the four genes: {len(rows):,}")
if not rows:
    raise RuntimeError("no burden rows for the four genes")
D = pd.DataFrame(rows, columns=hdr)
for c in ("GENPOS", "A1FREQ", "N", "BETA", "SE", "CHISQ", "LOG10P"):
    D[c] = pd.to_numeric(D[c], errors="raise")
D["fg_gene"] = D.ID.str.split(".Mask").str[0]
D["gene"] = D.fg_gene.map(genes)
D["mask"] = D.ID.str.split(".", n=1).str[1]
D["OR"] = D.BETA.map(math.exp)
D = D.sort_values(["gene", "LOG10P", "PHENO"], ascending=[True, False, True]).reset_index(drop=True)
D.to_csv(RES / "lof_rows.tsv", sep="\t", index=False)

T = []
for c in CASES:
    m = D[(D.fg_gene == c["fg_gene"]) & (D.PHENO == c["endpoint"])]
    if len(m) != 1:
        raise RuntimeError(f"{c['gene']} {c['endpoint']}: expected one burden row, found {len(m)}")
    r = m.iloc[0]
    T.append(dict(gene=c["gene"], endpoint=c["endpoint"], mask=r["mask"], A1FREQ=r.A1FREQ, N=int(r.N), BETA=r.BETA,
                  SE=r.SE, OR=r.OR, LOG10P=r.LOG10P, z=r.BETA / r.SE,
                  n_endpoints=int((D.fg_gene == c["fg_gene"]).sum())))
T = pd.DataFrame(T)
T.to_csv(RES / "lof_targets.tsv", sep="\t", index=False)
print(T.to_string(index=False))

# Variants in each gene's mask (one line per gene: gene, comma-separated variant ids).
M = pd.read_csv(FG / "finngen_R12_lof_variants.txt", sep="\t", header=None, names=["fg_gene", "variants"])
nv = M.variants.str.split(",").str.len()
tested = M.fg_gene.isin(file_genes)        # genes whose mask has burden results in the file
if not file_genes <= set(M.fg_gene):
    raise RuntimeError(f"{len(file_genes - set(M.fg_gene))} genes with burden rows have no mask definition")
write_json(dict(lof_file_rows=n, lof_file_endpoints=len(file_phenos), lof_file_genes=len(file_genes),
                lof_genes_with_mask=int(len(M)), lof_genes_single_variant=int((nv == 1).sum()),
                lof_genes_single_variant_frac=float((nv == 1).mean()),
                lof_tested_genes_single_variant=int((tested & (nv == 1)).sum()),
                lof_tested_genes_single_variant_frac=float((nv[tested] == 1).mean())),
           RES / "numbers_01.json")
print(f"genes with a mask: {len(M)}; masks of one variant: {(nv == 1).sum()}")
print(f"genes with burden rows: {len(file_genes)}; of these, masks of one variant: {(tested & (nv == 1)).sum()}; "
      f"endpoints in the file: {len(file_phenos)}")
M = M[M.fg_gene.isin(genes)].copy()
if len(M) != len(genes):
    raise RuntimeError(f"mask definitions found for {len(M)} of {len(genes)} genes")
M["gene"] = M.fg_gene.map(genes)
M["n_variants"] = M.variants.str.split(",").str.len()
M = M.sort_values("gene")[["gene", "fg_gene", "n_variants", "variants"]]
M.to_csv(RES / "lof_masks.tsv", sep="\t", index=False)
print(M.to_string(index=False))

man = pd.read_csv(FG / "finngen_R12_manifest.tsv", sep="\t")
eps = [c["endpoint"] for c in CASES] + ["G6_MS"]
mc = man[man.phenocode.isin(eps)][["phenocode", "phenotype", "num_cases", "num_controls"]].sort_values("phenocode")
if len(mc) != len(eps):
    raise RuntimeError("manifest lacks an endpoint")
mc.to_csv(RES / "manifest_counts.tsv", sep="\t", index=False)

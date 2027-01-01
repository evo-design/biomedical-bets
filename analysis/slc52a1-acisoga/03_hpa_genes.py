"""Two light context checks.
(1) Human Protein Atlas 26 consensus tissue RNA: Spearman correlation across tissues of SLC52A1 with AOC1 (diamine
    oxidase) and with control genes, and the rank of AOC1 among all genes expressed (nTPM > 0) in at least 5 tissues.
(2) GENCODE v44 protein-coding genes (records extracted by fetch_data.sh) in GRCh38 chr17:4.90-5.20 Mb, for the locus map.
Writes results/hpa_coexpression.json and results/locus_genes.tsv.
"""
import json
import re
import zipfile

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import DL, RES

z = zipfile.ZipFile(DL / "hpa" / "rna_tissue_consensus.tsv.zip")
d = pd.read_csv(z.open(z.namelist()[0]), sep="\t")
m = d.pivot_table(index="Gene name", columns="Tissue", values="nTPM", aggfunc="first")
a = m.loc["SLC52A1"]
out = {"n_tissues": int(a.notna().sum()), "n_genes_table": int(m.shape[0])}
for g in ["AOC1", "SLC52A2", "SLC52A3", "RNF167", "CAMTA2", "ENO3", "PAOX", "SAT1"]:
    r, p = spearmanr(a, m.loc[g])
    out[f"rho_{g}"] = float(r)
    out[f"p_{g}"] = float(p)
ok = m[(m > 0).sum(axis=1) >= 5]
rk = ok.rank(axis=1)                                   # Spearman = Pearson on average ranks
ra = a.rank()
x = rk.sub(rk.mean(axis=1), axis=0)
y = ra - ra.mean()
rho = (x * y).sum(axis=1) / np.sqrt((x ** 2).sum(axis=1) * (y ** 2).sum())
rho = rho.drop("SLC52A1").dropna().sort_values(ascending=False, kind="mergesort")
out["n_genes_ranked"] = int(len(rho))
out["aoc1_rank"] = int((rho > rho["AOC1"]).sum()) + 1
out["slc52a1_top_tissues"] = {k: float(v) for k, v in a.sort_values(ascending=False).head(5).items()}
out["aoc1_top_tissues"] = {k: float(v) for k, v in m.loc["AOC1"].sort_values(ascending=False).head(5).items()}
json.dump(out, open(RES / "hpa_coexpression.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1, sort_keys=True))

rows = []
with open(DL / "gencode" / "chr17_4.9-5.2Mb_genes.gtf") as fh:
    for line in fh:
        if not line.startswith("chr17\t"):
            continue
        f = line.split("\t")
        if f[2] != "gene":
            continue
        s, e = int(f[3]), int(f[4])
        if e < 4_900_000 or s > 5_200_000:
            continue
        gt = re.search(r'gene_type "([^"]+)"', f[8]).group(1)
        if gt != "protein_coding":
            continue
        rows.append(dict(gene=re.search(r'gene_name "([^"]+)"', f[8]).group(1), start=s, end=e, strand=f[6]))
pd.DataFrame(rows).sort_values("start").to_csv(RES / "locus_genes.tsv", sep="\t", index=False)
print(len(rows), "protein-coding genes in the map window")

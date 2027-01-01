"""Compare gene totals between the deposited GSE198520 count matrix and NCBI's recount of the same reads.

For each gene symbol shared by the two tables: total counts over the 91 biopsies present in both, the number of
biopsies with any count, and a depth-scaled fold change ((NCBI + 1) / (deposited + 1) divided by the ratio of table
totals). A gene is "lost" when the fold change is at least 10, among genes with at least 1,000 NCBI counts. Genes in
cytogenetic band 6p21 (NCBI gene_info map_location) are compared with all others, and the 6p21 sub-bands are split.
Writes results/genes.tsv, results/key_genes.tsv, results/tables.json and results/input_sha256.tsv.
"""
import gzip
import hashlib
import json
import re

import numpy as np
import pandas as pd
from scipy import stats

from common import DATA, GEO, RES, deposited, gene_info, ncbi, series_meta

rows = []
for p in sorted(DATA.rglob("*")):
    if p.is_file() and ".part" not in p.name:
        rows.append((str(p.relative_to(DATA)), hashlib.sha256(p.read_bytes()).hexdigest()))
pd.DataFrame(rows, columns=["file", "sha256"]).to_csv(RES / "input_sha256.tsv", sep="\t", index=False)

meta = series_meta()
dep = deposited(meta)
nc = ncbi()
S = list(nc.columns)
shared = dep.index.intersection(nc.index)
A = dep.loc[shared, S]
N = nc.loc[shared, S]
Ag, Ng = A.sum(axis=1), N.sum(axis=1)
ratio = Ng.sum() / Ag.sum()
gi = gene_info()
loc = gi.drop_duplicates("Symbol", keep=False).set_index("Symbol").map_location.reindex(shared).fillna("")
g = pd.DataFrame({"deposited": Ag, "ncbi": Ng, "fold": ((Ng + 1) / (Ag + 1)) / ratio, "band": loc,
                  "deposited_detected": (A > 0).sum(axis=1), "ncbi_detected": (N > 0).sum(axis=1)})
g["region_6p21"] = g.band.str.match(r"^6p21(?:[.]|$|\s)")
g["expressed"] = g.ncbi >= 1000
g["lost"] = g.fold >= 10
g.to_csv(RES / "genes.tsv", sep="\t", index_label="symbol", float_format="%.6g")

out = {"deposited_genes": int(dep.shape[0]), "deposited_samples": int(dep.shape[1]), "ncbi_genes_raw": int(ncbi(False).shape[0]),
       "ncbi_samples": len(S), "shared_symbols": int(len(shared)), "depth_ratio": float(ratio),
       "expressed": int(g.expressed.sum()), "expressed_lost": int((g.expressed & g.lost).sum()),
       "patients": int(meta.donor.nunique())}
# study design from the series summary ("before and N weeks after treatment")
with gzip.open(GEO / "GSE198520_series_matrix.txt.gz", "rt") as f:
    summary = next(s for s in f if s.startswith("!Series_summary"))
weeks = re.findall(r"before and (\d+) weeks after", summary)
assert len(weeks) == 1, "follow-up interval not found in the series summary"
out["weeks"] = int(weeks[0])

# key genes: totals over all 92 deposited biopsies and the 91 NCBI biopsies
key = ["TNF", "HLA-DRA", "LTB", "LTA", "HLA-A", "HLA-B", "HLA-C", "HLA-DPA1", "HLA-DRB1", "HLA-DQA1", "B2M", "CD74",
       "CD68", "CCL18", "CCL5", "GAPDH"]
kr = []
for k in key:
    kr.append(dict(gene=k, deposited_total_92=int(dep.loc[k].sum()) if k in dep.index else None,
                   deposited_detected_92=int((dep.loc[k] > 0).sum()) if k in dep.index else None,
                   ncbi_total_91=int(nc.loc[k, S].sum()) if k in nc.index else None,
                   ncbi_detected_91=int((nc.loc[k, S] > 0).sum()) if k in nc.index else None,
                   fold=float(g.loc[k, "fold"]) if k in g.index else None, band=g.loc[k, "band"] if k in g.index else None))
kt = pd.DataFrame(kr)
kt.to_csv(RES / "key_genes.tsv", sep="\t", index=False, float_format="%.6g")
out["key_genes"] = {r.gene: {c: (None if pd.isna(getattr(r, c)) else getattr(r, c)) for c in kt.columns if c != "gene"}
                    for r in kt.itertuples()}


def fisher(mask_a, mask_lost):
    a = int((mask_a & mask_lost).sum()); b = int(mask_a.sum())
    c = int((~mask_a & mask_lost).sum()); d = int((~mask_a).sum())
    OR, p = stats.fisher_exact([[a, b - a], [c, d - c]])
    return dict(in_lost=a, in_n=b, out_lost=c, out_n=d, OR=float(OR), P=float(p),
                ratio=float((a / b) / (c / d)) if b and c else None)


e = g[g.expressed]
out["band_6p21"] = fisher(e.region_6p21, e.lost)
sub = e[e.region_6p21]
for name, pat in [("6p21.33", r"^6p21\.33"), ("6p21.32", r"^6p21\.32"), ("6p21.1-6p21.31", r"^6p21\.(1|2|31)")]:
    m = sub.band.str.match(pat)
    out[f"sub_{name}"] = {"lost": int((m & sub.lost).sum()), "n": int(m.sum())}
out["sub_unassigned"] = int((~sub.band.str.match(r"^6p21\.(1|2|31|32|33)")).sum())
json.dump(out, open(RES / "tables.json", "w"), indent=1, sort_keys=True, default=str)
print(json.dumps(out, indent=1, sort_keys=True, default=str))

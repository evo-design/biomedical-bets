"""HHLA2 across eleven tissues of 24 guinea pigs and 24 naked mole-rats (Bens et al. 2018 count tables).

Reads DATA/geo/GSE98653_GP_counts.xls.gz (guinea pig), GSE98663_NMR_counts.xls.gz and GSE98667_NMR_count.xls.gz
(naked mole-rat; the liver table is joined by row). Counts per million use every row of a library as the denominator;
gene symbols that occur twice are dropped. Column names carry animal (third field) and tissue (last field).

  1. Median HHLA2 and TMIGD2 CPM per species and tissue.
  2. Paired within-animal comparisons of HHLA2 between brain (cerebellum, hypothalamus) and periphery (liver, skin).
  3. Tissue-choice search over all shared genes: for each gene, the best score over every choice of two tissues A and
     two other tissues B (1,980 choices of eleven tissues), where the score is the smallest of the eight log2 median
     contrasts (guinea pig A above B, naked mole-rat B above A; pseudocount 0.25 CPM). HHLA2's rank, its best choice,
     sensitivity runs (without liver, without ovary and testis, pseudocount 0.05 and 1), and how many genes score above
     2 and 4 log2 units.

Writes results/bens_tissue_medians.tsv, results/bens_hhla2_samples.tsv, results/bens_paired.tsv,
results/bens_search.tsv, results/bens_search_top.tsv, and results/bens.json.
"""
import gzip
import io
import itertools
import json

import numpy as np
import pandas as pd

from common import DATA, PC, RES

RES.mkdir(exist_ok=True)
G = DATA / "geo"


def load(f):
    df = pd.read_excel(io.BytesIO(gzip.open(G / f).read()), sheet_name=0, engine="xlrd")
    return df.rename(columns={df.columns[0]: "Gene"})


gp = load("GSE98653_GP_counts.xls.gz")
nm = load("GSE98663_NMR_counts.xls.gz")
nl = load("GSE98667_NMR_count.xls.gz")
if not (nm.Gene.values == nl.Gene.values).all():
    raise SystemExit("naked mole-rat main and liver tables have different gene order")
nmr = pd.concat([nm, nl.drop(columns="Gene")], axis=1)
out = {}


def prep(df, name):
    g = df.Gene.astype(str)
    cnt = df.drop(columns="Gene").apply(pd.to_numeric, errors="coerce").fillna(0)
    cpm = cnt / cnt.sum(axis=0) * 1e6
    cpm.index = g
    dup = g[g.duplicated(keep=False)].unique()
    cpm = cpm[~cpm.index.isin(dup)]
    meta = pd.DataFrame({"col": cpm.columns})
    parts = meta.col.str.split("_")
    meta["animal"] = parts.str[2]
    meta["tissue"] = parts.str[-1]
    out[name] = dict(n_libraries=int(cnt.shape[1]), n_rows=int(cnt.shape[0]), n_duplicated=int(len(dup)),
                     n_animals=int(meta.animal.nunique()), n_tissues=int(meta.tissue.nunique()))
    return cpm, meta.set_index("col")


sets = {"GP": prep(gp, "GP"), "NMR": prep(nmr, "NMR")}

# 1. tissue medians and per-sample HHLA2
med_rows, samp = [], []
for sp, (cpm, meta) in sets.items():
    for gene in ("HHLA2", "TMIGD2"):
        med = cpm.loc[gene].groupby(meta.loc[cpm.columns, "tissue"].values).median()
        n = meta.tissue.value_counts()
        for t, v in med.items():
            med_rows.append(dict(species=sp, gene=gene, tissue=t, n=int(n[t]), median_cpm=float(v)))
    for c in cpm.columns:
        samp.append(dict(species=sp, animal=meta.loc[c, "animal"], tissue=meta.loc[c, "tissue"],
                         hhla2_cpm=float(cpm.loc["HHLA2", c]), tmigd2_cpm=float(cpm.loc["TMIGD2", c])))
M = pd.DataFrame(med_rows)
M.to_csv(RES / "bens_tissue_medians.tsv", sep="\t", index=False, float_format="%.4f")
pd.DataFrame(samp).to_csv(RES / "bens_hhla2_samples.tsv", sep="\t", index=False, float_format="%.4f")

# 2. paired within-animal comparisons
pr = []
for sp, (cpm, meta) in sets.items():
    v = cpm.loc["HHLA2"]
    for t1, t2 in [("CER", "LVR"), ("HYP", "SKN"), ("CER", "SKN"), ("HYP", "LVR")]:
        a = v[meta.index[meta.tissue == t1]]
        a.index = meta.loc[a.index, "animal"]
        b = v[meta.index[meta.tissue == t2]]
        b.index = meta.loc[b.index, "animal"]
        com = a.index.intersection(b.index)
        pr.append(dict(species=sp, brain=t1, periphery=t2, n=len(com), brain_higher=int((a[com] > b[com]).sum()),
                       periphery_higher=int((a[com] < b[com]).sum())))
pd.DataFrame(pr).to_csv(RES / "bens_paired.tsv", sep="\t", index=False)

# 3. tissue-choice search
gmed = sets["GP"][0].T.groupby(sets["GP"][1].loc[sets["GP"][0].columns, "tissue"].values).median().T
nmed = sets["NMR"][0].T.groupby(sets["NMR"][1].loc[sets["NMR"][0].columns, "tissue"].values).median().T
shared = gmed.index.intersection(nmed.index)


def search(pc, exclude=()):
    tis = [t for t in sorted(gmed.columns) if t not in exclude]
    Gm = np.log2(gmed.loc[shared, tis].values + pc)
    Nm = np.log2(nmed.loc[shared, tis].values + pc)
    best = np.full(len(shared), -np.inf)
    bestc = [None] * len(shared)
    nchoice = 0
    for A in itertools.combinations(range(len(tis)), 2):
        rest = [i for i in range(len(tis)) if i not in A]
        for B in itertools.combinations(rest, 2):
            nchoice += 1
            s = np.minimum(Gm[:, list(A)].min(1) - Gm[:, list(B)].max(1), Nm[:, list(B)].min(1) - Nm[:, list(A)].max(1))
            upd = s > best
            best[upd] = s[upd]
            for i in np.where(upd)[0]:
                bestc[i] = ("+".join(tis[j] for j in A), "+".join(tis[j] for j in B))
    order = np.argsort(-best, kind="stable")
    rank = {shared[i]: k + 1 for k, i in enumerate(order)}
    return nchoice, best, bestc, order, rank


srows, top = [], []
for label, pc, ex in [("main", PC, ()), ("no_liver", PC, ("LVR",)), ("no_gonads", PC, ("OVR", "TES")),
                      ("pc0.05", 0.05, ()), ("pc1", 1.0, ())]:
    nc, best, bestc, order, rank = search(pc, ex)
    h = list(shared).index("HHLA2")
    srows.append(dict(run=label, pseudocount=pc, excluded=",".join(ex), n_choices=nc, n_genes=len(shared),
                      hhla2_rank=rank["HHLA2"], hhla2_score=float(best[h]), hhla2_high=bestc[h][0], hhla2_low=bestc[h][1],
                      top_gene=shared[order[0]], top_score=float(best[order[0]]),
                      n_above_2=int((best > 2).sum()), n_above_3=int((best > 3).sum()), n_above_4=int((best > 4).sum())))
    if label == "main":
        for i in order[:10]:
            top.append(dict(gene=shared[i], score=float(best[i]), gp_high=bestc[i][0], nmr_high=bestc[i][1]))
        main_scores = best
S = pd.DataFrame(srows)
S.to_csv(RES / "bens_search.tsv", sep="\t", index=False, float_format="%.4f")
pd.DataFrame(top).to_csv(RES / "bens_search_top.tsv", sep="\t", index=False, float_format="%.4f")
np.savetxt(RES / "bens_search_scores.txt", np.sort(main_scores)[::-1], fmt="%.4f")
out["n_shared_genes"] = int(len(shared))
json.dump(out, open(RES / "bens.json", "w"), indent=1)
print(M[M.gene == "HHLA2"].pivot(index="tissue", columns="species", values="median_cpm").round(3))
print(pd.DataFrame(pr))
print(S.to_string())
print(pd.DataFrame(top).to_string())

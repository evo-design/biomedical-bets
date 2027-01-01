"""ADORA2A detection in D2 spiny nuclei and the genome-wide nesting test in the two deposited matrices.

Detection: D2-only spiny nuclei (GSE161045: 300-6,500 genes, mitochondrial UMIs < 10%, one of PPP1R1B/PDE10A/RGS9
and one of GAD1/GAD2/SLC32A1, DRD2 > 0, DRD1 = 0; GSE293075: author SPN singlets with DRD2 > 0, DRD1 = 0) against the
author-labelled D2 nuclei of GSE225158.

Nesting test: every GENCODE v32 gene (UCSC table) measured in all three matrices with >= 1 CPM in GSE225158 is
classed by its overlap with annotation features that exist in the GSE161045 feature list but not in GSE225158
(the comparison matrix was built on a reference without readthrough genes):
  same      >= 99% of the gene span covered by such a feature on the same strand (and < 99% by one on the other)
  opposite  >= 99% covered on the opposite strand only (control: an unstranded loss would hit these too)
  other     neither
A gene is low when (CPM + 0.01) / (CPM in GSE225158 + 0.01) < 0.1, and low in both when that holds in GSE161045
and in GSE293075. ADORA2A, SPECC1L and ADORA2A-AS1 are left out of the genome-wide classes.
Outputs: results/n1_detection.tsv, results/n2_classes.tsv, results/n2_genes.tsv, results/n2_named_genes.tsv,
         results/n2_universe.tsv (the genes of the CPM denominators, with their GSE225158 totals)
"""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
W = DATA / "readthrough-undercount" / "work"
DL = DATA / "readthrough-undercount" / "dl"
R = A / "results"
R.mkdir(exist_ok=True)


def panel(ds):
    m = sparse.load_npz(W / f"panel_{ds}.npz").tocsc()
    g = pd.read_csv(W / f"panel_{ds}_genes.txt", header=None)[0].astype(str).tolist()
    return m, g


def col(m, g, name):
    return np.asarray(m[:, g.index(name)].todense()).ravel()


GENES = ["ADORA2A", "SPECC1L", "ADORA2A-AS1", "GPR6", "SPECC1L-ADORA2A", "PENK", "DRD2"]
rows = []
m, g = panel("GSE161045")
c = pd.read_csv(W / "cells_GSE161045.tsv", sep="\t")
x = lambda n: col(m, g, n)  # noqa: E731
elig = ((c.ngenes >= 300) & (c.ngenes <= 6500) & (c.umi > 0) & (c.mito < 0.1 * c.umi)).to_numpy()
spiny = ((x("PPP1R1B") + x("PDE10A") + x("RGS9")) >= 1) & ((x("GAD1") + x("GAD2") + x("SLC32A1")) >= 1)
d1, d2 = x("DRD1") > 0, x("DRD2") > 0
for k, mask in {"D2only": elig & spiny & d2 & ~d1, "D1only": elig & spiny & d1 & ~d2}.items():
    for gene in GENES:
        v = x(gene)[mask]
        rows.append(["GSE161045", k, gene, int(mask.sum()), int((v > 0).sum()), (v > 0).mean(), v.sum() * 1e6 / c.umi[mask].sum()])
m, g = panel("GSE293075")
c = pd.read_csv(W / "cells_GSE293075.tsv", sep="\t")
x = lambda n: col(m, g, n)  # noqa: E731
spn = ((c.newannot == "SPN") & (c.doublet_status == "Singlet")).to_numpy()
d1, d2 = x("DRD1") > 0, x("DRD2") > 0
for k, mask in {"D2only": spn & d2 & ~d1, "D1only": spn & d1 & ~d2}.items():
    for gene in GENES:
        v = x(gene)[mask]
        rows.append(["GSE293075", k, gene, int(mask.sum()), int((v > 0).sum()), (v > 0).mean(), v.sum() * 1e6 / c.umi_mtx[mask].sum()])
m, g = panel("GSE225158")
c = pd.read_csv(W / "cells_GSE225158.tsv", sep="\t")
x = lambda n: col(m, g, n)  # noqa: E731
for k in ["D2-Matrix", "D2-Striosome", "D1-Matrix"]:
    mask = (c.celltype2 == k).to_numpy()
    for gene in GENES:
        if gene not in g:
            continue
        v = x(gene)[mask]
        rows.append(["GSE225158", k, gene, int(mask.sum()), int((v > 0).sum()), (v > 0).mean(), v.sum() * 1e6 / c.umi[mask].sum()])
n1 = pd.DataFrame(rows, columns="dataset group gene n_nuclei n_detected frac cpm".split())
n1.to_csv(R / "n1_detection.tsv", sep="\t", index=False, float_format="%.6g")
print(n1.to_string())

# ---------------------------------------------------------------- genome-wide nesting test
spans = []
prim = {f"chr{i}" for i in list(range(1, 23)) + ["X", "Y"]}
with gzip.open(DL / "ucsc" / "wgEncodeGencodeCompV32.txt.gz", "rt") as f:
    for line in f:
        v = line.split("\t")
        if v[2] in prim:
            spans.append((v[12], v[2], v[3], int(v[4]), int(v[5])))
s = pd.DataFrame(spans, columns="gene chrom strand start end".split())
s = s.groupby(["gene", "chrom", "strand"]).agg(start=("start", "min"), end=("end", "max")).reset_index()
s = s[~s.gene.duplicated(keep=False)].set_index("gene")


def tot(ds):
    t = pd.read_csv(W / f"totals_{ds}.tsv", sep="\t")
    t = t[~t.dup]
    return t.set_index("gene").total


xu, ou, th = tot("GSE161045"), tot("GSE225158"), tot("GSE293075")
genes = s.index[s.index.isin(xu.index)]
z = s.loc[genes].copy()
z["xu"] = xu.reindex(z.index)
z["ou"] = ou.reindex(z.index)
z["th"] = th.reindex(z.index)
comp = z[z.ou.isna()]                          # features of the GSE161045 annotation absent by name from GSE225158
test = z[z.ou.notna() & z.th.notna()].copy()   # genes measurable in all three
for k in ["xu", "ou", "th"]:
    test[k + "_cpm"] = test[k] * 1e6 / test[k].sum()
# The CPM denominators above sum over these genes (measurable in all three matrices). 03_survey.py normalizes every
# other matrix, and GSE225158 again, over the part of this universe that the matrix contains.
test[["ou"]].rename_axis("gene").to_csv(R / "n2_universe.tsv", sep="\t")
same = np.zeros(len(test))
opp = np.zeros(len(test))
same_name = np.array(["."] * len(test), dtype=object)
for chrom, cc in comp.groupby("chrom"):
    idx = np.where(test.chrom.to_numpy() == chrom)[0]
    if not len(idx):
        continue
    L, H, S, N = cc.start.to_numpy(), cc.end.to_numpy(), cc.strand.to_numpy(), cc.index.to_numpy()
    for i in idx:
        r = test.iloc[i]
        ov = np.clip(np.minimum(r.end, H) - np.maximum(r.start, L), 0, None) / (r.end - r.start)
        ss = np.where(S == r.strand, ov, 0)
        oo = np.where(S != r.strand, ov, 0)
        if ss.max() > same[i]:
            same[i] = ss.max()
            same_name[i] = N[ss.argmax()]
        opp[i] = max(opp[i], oo.max())
test["same"] = same
test["opp"] = opp
test["same_name"] = same_name
test["r1"] = (test.xu_cpm + .01) / (test.ou_cpm + .01)
test["r3"] = (test.th_cpm + .01) / (test.ou_cpm + .01)
test["low_both"] = (test.r1 < .1) & (test.r3 < .1)
a = test[(test.ou_cpm >= 1) & ~test.index.isin(["ADORA2A", "SPECC1L", "ADORA2A-AS1"])]
cls = np.select([(a.same >= .99) & (a.opp < .99), (a.opp >= .99) & (a.same < .99), (a.same < .99) & (a.opp < .99)],
                ["same", "opposite", "other"], "both")
a = a.assign(cls=cls)
res = a.groupby("cls").agg(n=("low_both", "size"), low_both=("low_both", "sum"),
                           low_xu=("r1", lambda v: int((v < .1).sum())), low_th=("r3", lambda v: int((v < .1).sum())))
print(res)
res.to_csv(R / "n2_classes.tsv", sep="\t")
a.index.name = "gene"
a.reset_index().sort_values(["chrom", "start", "gene"]).to_csv(R / "n2_genes.tsv", sep="\t", index=False, float_format="%.6g")
named = test.loc[[g for g in ["ADORA2A", "MTAP", "SSTR2", "CRHR1", "BDKRB2", "GPR6", "PPP1R1B"] if g in test.index],
                 ["xu", "th", "ou", "xu_cpm", "th_cpm", "ou_cpm", "same", "same_name", "low_both"]]
named.to_csv(R / "n2_named_genes.tsv", sep="\t", float_format="%.6g")
print(named.to_string())

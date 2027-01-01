"""Length-age correlation in Tabula Muris Senis single-cell data, by organ and contrast of age groups.

Usage: python 02_tms.py ss2|10x
Two statistics per organ and contrast (older vs younger age group):
  pooled  log2 ratio of pooled mean CPM between the groups for genes with pooled mean CPM >= 10 (Smart-seq2) or >= 1
          (10x), Spearman correlation with log10 gene span; organs with >= 50 cells in each group.
          The ratio adds a pseudocount of 0.1 CPM to each group's pooled mean.
  donor   per-mouse pseudobulk log2(CPM + 1), per-gene Welch t with a variance offset (difference of means divided by
          the Welch SE plus 0.1 times the median Welch SE across genes; mice as replicates, samples pooled from two mice
          left out; genes with mean > 1),
          Spearman correlation with log10 gene span; organs with >= 2 mice in each group and >= 2,000 genes.
A negative correlation means long genes fall relative to short genes in the older group.
"""
import json
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

from common import (MIN_CELLS_ORGAN, MIN_CELLS_STRATUM, MIN_CPM, MIN_DONOR_GENES, MIN_MICE, MOUSE_SPANS, PSEUDO_CPM, RES,
                    S0_FRACTION, SS2, TENX)

label = sys.argv[1]
path, minexp = {"ss2": SS2, "10x": TENX}[label], MIN_CPM[label]
spans = pd.read_csv(MOUSE_SPANS, sep="\t").set_index("gene_id").span
A = ad.read_h5ad(path)
X = sp.csr_matrix(A.raw.X if A.raw is not None else A.X)
var = A.raw.var if A.raw is not None else A.var
gid = np.array([g.split(".")[0] for g in var.index])
obs = A.obs
age = obs["age"].astype(str).str.extract(r"(\d+)")[0].astype(float).values
tissue = obs["tissue"].astype(str).values
ctype = obs["cell_type"].astype(str).values
donor = obs["donor_id"].astype(str).values
# A few 3-month samples were pooled from two mice (Smart-seq2 "3_38_F/3_39_F", "3_10_M/3_11_M"; 10x "3-M-5/6",
# "3-M-7/8", "3-M-8/9"), and most of those mice also have their own samples. Pooled samples are left out of the
# mouse-level statistic, so each replicate is one mouse, and mice are counted individually in the QC table.
pooled_id = np.array(["/" in d for d in donor])


def mice_in(ids):
    """Individual mice behind donor IDs, splitting pooled IDs ("3_38_F/3_39_F" or "3-M-5/6")."""
    out = set()
    for d in ids:
        parts = d.split("/")
        out.add(parts[0])
        for q in parts[1:]:
            out.add(parts[0].rsplit("-", 1)[0] + "-" + q if q.isdigit() else q)
    return out


sex = obs["sex"].astype(str).values  # not adjusted for; the mice of each sex per age group are reported in the QC table
print(label, "cells", A.n_obs, "genes", len(gid), "ages", obs["age"].value_counts().to_dict(), flush=True)
samp = X.data[:100000]
if not np.all(samp == np.round(samp)):
    raise RuntimeError("raw matrix is not integer counts")
gl = np.array([spans.get(g, np.nan) for g in gid], float)
okg = np.isfinite(gl)
print("genes with a span", int(okg.sum()), flush=True)
lib = np.asarray(X.sum(1)).ravel()
det = np.diff(X.indptr)
cpm = sp.diags(1e6 / np.maximum(lib, 1)) @ X

qc = []
for a in sorted(set(age[np.isfinite(age)])):
    m = age == a
    qc.append({"age": int(a), "cells": int(m.sum()), "mice": len(mice_in(set(donor[m]))), "median_counts": float(np.median(lib[m])),
               "median_genes": float(np.median(det[m])), "organs": len(set(tissue[m])),
               "female_mice": len(mice_in(set(donor[m & (sex == "female")]))),
               "male_mice": len(mice_in(set(donor[m & (sex == "male")])))})
pd.DataFrame(qc).to_csv(RES / f"tms_{label}_qc.tsv", sep="\t", index=False)


def pooled(ma, mb):
    a = np.asarray(cpm[ma].mean(0)).ravel(); b = np.asarray(cpm[mb].mean(0)).ravel()
    keep = okg & ((a + b) / 2 >= minexp)
    return stats.spearmanr(np.log10(gl[keep]), np.log2((a[keep] + PSEUDO_CPM) / (b[keep] + PSEUDO_CPM))).statistic, int(keep.sum())


def welch_t(H, L):
    ma, mb = H.mean(0), L.mean(0)
    se = np.sqrt(H.var(0, ddof=1) / H.shape[0] + L.var(0, ddof=1) / L.shape[0])
    s0 = np.median(se[se > 0])
    return (ma - mb) / (se + S0_FRACTION * s0)


def donor_rho(mo, my):
    dh, dl = sorted(set(donor[mo & ~pooled_id])), sorted(set(donor[my & ~pooled_id]))
    if len(dh) < MIN_MICE or len(dl) < MIN_MICE:
        return np.nan, 0, len(dh), len(dl)
    rows = []
    for d in dl + dh:
        m = (mo | my) & (donor == d)
        rows.append(np.asarray(X[m].sum(0)).ravel())
    pb = np.vstack(rows).astype(float)
    lc = np.log2(pb / pb.sum(1, keepdims=True) * 1e6 + 1)
    k = (lc.mean(0) > 1) & okg
    if k.sum() < MIN_DONOR_GENES:
        return np.nan, int(k.sum()), len(dh), len(dl)
    t = welch_t(lc[len(dl):, k], lc[:len(dl), k])
    return stats.spearmanr(np.log10(gl[k]), t).statistic, int(k.sum()), len(dh), len(dl)


contrasts = [(24, 3), (18, 3), (21, 3), (24, 18), (30, 18), (18, 1), (21, 1), (24, 1), (30, 1), (3, 1)]
org_rows, strata_rows = [], []
for old, young in contrasts:
    if not ((age == old).any() and (age == young).any()):
        continue
    for t in sorted(set(tissue)):
        mo, my = (tissue == t) & (age == old), (tissue == t) & (age == young)
        row = {"contrast": f"{old}v{young}", "organ": t, "cells_old": int(mo.sum()), "cells_young": int(my.sum())}
        if mo.sum() >= MIN_CELLS_ORGAN and my.sum() >= MIN_CELLS_ORGAN:
            row["pooled_rho"], row["pooled_genes"] = pooled(mo, my)
        if mo.any() and my.any():
            r, n, nh, nl = donor_rho(mo, my)
            row.update({"donor_rho": r, "donor_genes": n, "mice_old": nh, "mice_young": nl})
        if "pooled_rho" in row or np.isfinite(row.get("donor_rho", np.nan)):
            org_rows.append(row)
        for c in sorted(set(ctype[tissue == t])):
            mo2, my2 = mo & (ctype == c), my & (ctype == c)
            if mo2.sum() >= MIN_CELLS_STRATUM and my2.sum() >= MIN_CELLS_STRATUM:
                strata_rows.append({"contrast": f"{old}v{young}", "organ": t, "cell_type": c,
                                    "pooled_rho": pooled(mo2, my2)[0]})
    o = pd.DataFrame([r for r in org_rows if r["contrast"] == f"{old}v{young}"])
    print(label, f"{old}v{young}", "organs pooled", int(o.pooled_rho.notna().sum()) if "pooled_rho" in o else 0,
          "median", round(float(o.pooled_rho.median()), 4) if "pooled_rho" in o else None,
          "donor median", round(float(o.donor_rho.median()), 4) if "donor_rho" in o else None, flush=True)
pd.DataFrame(org_rows).to_csv(RES / f"tms_{label}_organs.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(strata_rows).to_csv(RES / f"tms_{label}_strata.tsv", sep="\t", index=False, float_format="%.6g")
json.dump({"cells": int(A.n_obs), "genes": int(len(gid)), "genes_with_span": int(okg.sum())},
          open(RES / f"tms_{label}_meta.json", "w"), indent=1)
print("done", label)

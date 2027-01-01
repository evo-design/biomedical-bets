#!/usr/bin/env python3
"""Negative-control distribution: the deletion-by-purity interaction for every gene in the EB++ RNA matrix.

Same cohort and model as the MTAP headline fit (common.h1_cohort): log2(EB++ + 1) of each gene on cancer-type-by-class
intercepts plus class-specific purity slopes (per 10 purity points), HC3 standard errors. Fitted for all genes at
once with the shared design matrix; genes with any missing value in the cohort or with median log2 RNA below 1 are
skipped.

Output: results/gene_scan.tsv (gene, median log2 RNA, interaction, HC3 SE, 95% CI).
"""
import gzip

import numpy as np
import pandas as pd

from common import DL, RES, h1_cohort, load_samples

Z = 1.959963984540054


def design(x):
    cells = sorted((x["type"] + "_" + x["cls"]).unique())
    lab = (x["type"] + "_" + x["cls"]).to_numpy()
    X = np.column_stack([(lab == c).astype(float) for c in cells] + [x["p10"].to_numpy(), (x["p10"] * x["isdel"]).to_numpy()])
    return X


def main():
    x = h1_cohort(load_samples())
    X = design(x)
    n, k = X.shape
    XtXi = np.linalg.inv(X.T @ X)
    A = XtXi @ X.T                                   # k x n
    h = np.einsum("ij,ji->i", X, A)                  # leverages
    a = A[-1]                                        # row of the interaction coefficient
    w = (a / (1 - h)) ** 2

    path = DL / "tcga" / "EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz"
    with gzip.open(path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        col = {}
        for i, s in enumerate(header[1:]):
            col.setdefault(s, i)                     # first column for a duplicated barcode
        idx = np.array([col[s] for s in x["sample"]])
        genes, Y = [], []
        for line in f:
            p = line.rstrip("\n").replace("\tNA", "\tnan").split("\t")
            p = [t if t else "nan" for t in p]
            v = np.array(p[1:], dtype=float)[idx]
            if np.isnan(v).any() or np.median(v) < 1:
                continue
            genes.append(p[0])
            Y.append(v)
    Y = np.vstack(Y).T                               # n x G
    med = np.median(Y, axis=0)
    B = A @ Y
    Y -= X @ B                                       # residuals, in place
    Y **= 2
    se = np.sqrt(w @ Y)
    est = B[-1]
    out = pd.DataFrame({"gene": genes, "median_log2": med, "interaction": est, "se": se,
                        "lo": est - Z * se, "hi": est + Z * se})
    out = out.drop_duplicates("gene").sort_values("gene")
    out.to_csv(RES / "gene_scan.tsv", sep="\t", index=False, float_format="%.5f")
    m = out.set_index("gene").loc["MTAP"]
    print(f"cohort n={n}, k={k}; genes scanned: {len(out)}; MTAP interaction {m.interaction:.4f} ({m.lo:.4f} to {m.hi:.4f})")


if __name__ == "__main__":
    main()

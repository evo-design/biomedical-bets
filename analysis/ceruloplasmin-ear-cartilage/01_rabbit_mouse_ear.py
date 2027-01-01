"""Step 01. Ceruloplasmin (CP) in rabbit and mouse ear-pinna wounds, GSE301379 (10x filtered matrices).

For each library: quality filter (300-6,500 genes, <= 20% mitochondrial counts); cartilage-class cells (>= 2 of 7
cartilage markers detected); CP-high cells (>= 10 CP counts and >= 0.5% of the cell's counts; strict: >= 20 and >= 1%);
the cartilage-class fraction expected among other cells of the same sequencing depth (20 within-library depth bins,
weighted to the CP-high cells' depth distribution); CP counts per million (CPM) pooled over cartilage-class and other
cells; and a whole-library pseudobulk of every gene.

Writes results/gse301379_libraries.tsv, results/gse301379_pseudobulk.tsv.gz, results/gse301379_cphigh_depth.tsv.
"""
import numpy as np
import pandas as pd

from common import CART, DL, GSE301379, RES, gene_counts, qc_mask, read_10x_tar

rows, pb, depth_rows = [], {}, []
for lib, fn in GSE301379.items():
    X, sym = read_10x_tar(DL / fn)
    keep, _ = qc_mask(X, sym)
    X = X[keep]
    umi = np.asarray(X.sum(1)).ravel()
    pb[lib] = pd.Series(np.asarray(X.sum(0)).ravel(), index=sym).groupby(level=0).sum()
    cp = gene_counts(X, sym, "CP")
    n_cart = sum((gene_counts(X, sym, g) > 0).astype(int) for g in CART)
    cart = n_cart >= 2
    acan_col2 = (gene_counts(X, sym, "ACAN") > 0) & (gene_counts(X, sym, "COL2A1") > 0)
    r = dict(library=lib, species="rabbit" if lib.startswith("R") else "mouse", day=int(lib[1:].rstrip("ab")),
             cells=int(X.shape[0]), umi=int(umi.sum()), cart_cells=int(cart.sum()), cart_frac=cart.mean(),
             cp_cpm_all=cp.sum() / umi.sum() * 1e6,
             cp_cpm_cart=cp[cart].sum() / umi[cart].sum() * 1e6,
             cp_cpm_noncart=cp[~cart].sum() / umi[~cart].sum() * 1e6)
    bins = np.quantile(umi, np.linspace(0, 1, 21))
    b = np.clip(np.searchsorted(bins, umi, side="right") - 1, 0, 19)
    for tag, (mr, mf) in {"": (10, 0.005), "_strict": (20, 0.01)}.items():
        hi = (cp >= mr) & (cp / umi >= mf)
        w = np.bincount(b[hi], minlength=20) / max(hi.sum(), 1)
        exp_c = exp_b = 0.0
        for k in range(20):
            o = (~hi) & (b == k)
            if w[k] > 0 and o.sum() > 0:
                exp_c += w[k] * cart[o].mean()
                exp_b += w[k] * acan_col2[o].mean()
        r["cphigh" + tag] = int(hi.sum())
        r["cphigh_cart" + tag] = int(cart[hi].sum())
        r["cphigh_acan_col2" + tag] = int(acan_col2[hi].sum())
        r["other_cart_frac_raw" + tag] = cart[~hi].mean()
        r["other_cart_frac_depthmatched" + tag] = exp_c if hi.any() else np.nan
        r["other_acan_col2_frac_depthmatched" + tag] = exp_b if hi.any() else np.nan
        if tag == "" and lib == "R5":
            for k in range(20):
                o = (~hi) & (b == k)
                depth_rows.append(dict(library=lib, depth_bin=k, cphigh_cells=int((hi & (b == k)).sum()),
                                       other_cells=int(o.sum()), other_cart_frac=cart[o].mean() if o.any() else np.nan))
    rows.append(r)
    print(lib, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    del X

pd.DataFrame(rows).to_csv(RES / "gse301379_libraries.tsv", sep="\t", index=False, float_format="%.10g")
pd.DataFrame(depth_rows).to_csv(RES / "gse301379_cphigh_depth.tsv", sep="\t", index=False, float_format="%.10g")
P = pd.DataFrame(pb).fillna(0).astype(np.int64).sort_index()
P.index.name = "gene"
P.to_csv(RES / "gse301379_pseudobulk.tsv.gz", sep="\t", compression={"method": "gzip", "mtime": 0})

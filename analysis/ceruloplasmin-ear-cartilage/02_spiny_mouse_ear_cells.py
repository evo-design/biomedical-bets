"""Step 02. CP in a second spiny-mouse (Acomys) versus laboratory-mouse (Mus) ear-punch single-cell series, GSE182141
(days 0, 3, 5, 10, and 15; raw 10x matrices with every barcode).

Cells: at least 500 counts, 300-6,500 genes, and <= 20% mitochondrial counts where MT- genes are annotated (the
Acomys annotation has none). Per library: pooled CPM of CP, MMP3 (injury-induction control), and FAM171B in all cells
and in cartilage-class cells (>= 2 of 7 cartilage markers), and the number of CP-high cells (as in step 01).

Writes results/gse182141_libraries.tsv.
"""
import re
import tarfile

import numpy as np
import pandas as pd

from common import CART, DL, RES, gene_counts, qc_mask, read_10x_tar

tar = DL / "GSE182141_RAW.tar"
with tarfile.open(tar) as tf:
    libs = sorted({re.sub(r"_(barcodes|genes|features|matrix)\..*$", "", n) for n in tf.getnames()})
rows = []
for lib in libs:
    X, sym = read_10x_tar(tar, prefix=lib)
    keep, has_mt = qc_mask(X, sym, min_umi=500)
    X = X[keep]
    umi = np.asarray(X.sum(1)).ravel()
    cart = sum((gene_counts(X, sym, g) > 0).astype(int) for g in CART) >= 2
    cp = gene_counts(X, sym, "CP")
    m = re.search(r"_(Mus|Aco)(\d\d)$", lib)
    r = dict(library=lib, species=m.group(1), day=int(m.group(2)), cells=int(X.shape[0]), mt_annotated=has_mt,
             umi=int(umi.sum()), cart_cells=int(cart.sum()), cart_frac=cart.mean(),
             cphigh=int(((cp >= 10) & (cp >= 0.005 * umi)).sum()))
    for g in ["CP", "MMP3", "FAM171B"]:
        v = gene_counts(X, sym, g)
        r[f"{g.lower()}_cpm_all"] = v.sum() / umi.sum() * 1e6
        r[f"{g.lower()}_cpm_cart"] = v[cart].sum() / umi[cart].sum() * 1e6 if cart.any() else np.nan
    rows.append(r)
    print(lib, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    del X
pd.DataFrame(rows).to_csv(RES / "gse182141_libraries.tsv", sep="\t", index=False, float_format="%.10g")

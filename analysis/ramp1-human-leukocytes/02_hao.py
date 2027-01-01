"""Donor x cell-type pseudobulk of the Hao et al. 2021 PBMC CITE-seq RNA counts (3' kit; GEO GSE164378).

Sums raw RNA counts and counts cells with at least one count for every donor (8 donors, all three sampling days
pooled) and level-2 cell-type label of the authors. Output in DATA/<slug>/pb/hao/ in the same format as
01_pseudobulk.py. Skipped if the output exists."""
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from common import IN, PB, log

out = PB / "hao"
if (out / "genes.tsv").exists():
    log("hao: pseudobulk exists, skipped")
    raise SystemExit(0)
out.mkdir(parents=True, exist_ok=True)
H = IN / "hao"
X = scipy.io.mmread(H / "GSM5008737_RNA_3P-matrix.mtx.gz").tocsc()  # genes x cells
feat = pd.read_csv(H / "GSM5008737_RNA_3P-features.tsv.gz", sep="\t", header=None)[0].values
bc = pd.read_csv(H / "GSM5008737_RNA_3P-barcodes.tsv.gz", sep="\t", header=None)[0].values
assert X.shape == (len(feat), len(bc)), (X.shape, len(feat), len(bc))
meta = pd.read_csv(H / "GSE164378_sc.meta.data_3P.csv.gz", index_col=0)
assert set(meta.index) == set(bc), "barcodes and metadata differ"
meta = meta.reindex(bc)
log(f"hao: {X.shape[1]} cells x {X.shape[0]} genes, {meta.donor.nunique()} donors, {meta['celltype.l2'].nunique()} labels")
key = meta["donor"].astype(str) + "||" + meta["celltype.l2"].astype(str)
codes, uniq = pd.factorize(key, sort=True)
G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
Xt = X.T.tocsr().astype(np.float64)
counts = (G @ Xt).tocsr()
Xt.data = np.ones_like(Xt.data)
det = (G @ Xt).tocsr()
sp.save_npz(out / "counts.npz", counts)
sp.save_npz(out / "detected.npz", det)
grp = pd.DataFrame({"key": uniq})
grp[["donor", "celltype"]] = grp["key"].str.split(r"\|\|", n=1, expand=True)
grp["n_cells"] = np.bincount(codes, minlength=len(uniq))
grp[["donor", "celltype", "n_cells"]].to_csv(out / "groups.tsv", sep="\t", index=False)
pd.DataFrame({"ensembl": feat, "symbol": feat}).to_csv(out / "genes.tsv", sep="\t", index=False)
log(f"hao: {len(uniq)} donor x cell-type groups written to {out}")

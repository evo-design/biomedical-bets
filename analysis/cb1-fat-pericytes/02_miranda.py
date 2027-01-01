"""Type and pseudobulk the Miranda et al. 2025 human subcutaneous fat snRNA-seq pools (GEO GSE295708).

The 18 unfiltered Cell Ranger matrices (one per pool of donors: lean, obese, or after weight loss) are read in turn.
Barcodes with at least 500 reads and 250 genes are kept as nuclei; barcodes with 5 to 100 reads are summed into the
pool's ambient (empty-droplet) profile. Nuclei are typed by marker genes (common.type_nuclei; no author labels are
public), with a primary and a strict rule, and summed into pool x cell type pseudobulks for every gene.

    python3 analysis/cb1-fat-pericytes/02_miranda.py

Writes WORK/miranda_pseudobulk.npz, RES/miranda_pool_celltype.tsv, RES/miranda_typing.tsv and RES/miranda_pools.tsv.
Memory about 12 GB; about 10 minutes.
"""
import gzip
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import (DL, WORK, GENE, MARKERS_HS, NOT_EXPRESSED_HS, STRICT_MARGIN, STRICT_SHARE, read_mtx_stream,
                    rho_and_corrected, type_nuclei, wtsv)

t0 = time.time()
G = DL / "gse295708"

# pool titles and groups from the series matrix
rows = {}
with gzip.open(G / "GSE295708_series_matrix.txt.gz", "rt") as f:
    for line in f:
        if line.startswith("!Sample_title") or line.startswith("!Sample_geo_accession"):
            p = line.rstrip("\n").split("\t")
            rows[p[0]] = [x.strip('"') for x in p[1:]]
pools = pd.DataFrame({"gsm": rows["!Sample_geo_accession"], "title": rows["!Sample_title"]})
assert len(pools) == 18
pools["pool"] = pools.gsm.str[3:].astype(int) - 8955402      # GSM8955403 is pool 1 (file names carry the pool number)
pools["group"] = pools.title.str.split(", ").str[2]
pools = pools.sort_values("pool").reset_index(drop=True)
print(pools.to_string(), flush=True)

genes = None
mats, obs_l, soups = [], [], []
for _, row in pools.iterrows():
    gsm, p = row.gsm, row.pool
    feat = pd.read_csv(G / f"{gsm}_Pool_{p}_features.tsv.gz", sep="\t", header=None)
    if genes is None:
        genes = feat
    assert (genes[0].to_numpy() == feat[0].to_numpy()).all(), "feature order differs between pools"
    R, C, V = [], [], []
    for (nr, nc, nnz), r, c, v in read_mtx_stream(G / f"{gsm}_Pool_{p}_matrix.mtx.gz", nrows_expected=len(feat)):
        R.append(r.astype(np.int32)); C.append(c.astype(np.int32)); V.append(v.astype(np.int32))
    R = np.concatenate(R); C = np.concatenate(C); V = np.concatenate(V)
    tot = np.bincount(C, weights=V, minlength=nc)
    nfeat = np.bincount(C, minlength=nc)
    keep = (tot >= 500) & (nfeat >= 250)
    amb = (tot >= 5) & (tot <= 100)
    soups.append(np.bincount(R[amb[C]], weights=V[amb[C]], minlength=nr))
    newc = np.full(nc, -1, dtype=np.int64)
    newc[keep] = np.arange(keep.sum())
    k = keep[C]
    mats.append(sp.csr_matrix((V[k].astype(np.float32), (newc[C[k]], R[k])), shape=(int(keep.sum()), nr)))
    obs_l.append(pd.DataFrame({"pool": p, "group": row.group, "total": tot[keep], "n_genes": nfeat[keep]}))
    print(f"[{time.time() - t0:.0f}s] pool {p} ({row.group}): {nc} barcodes, {int(keep.sum())} nuclei, "
          f"{int(amb.sum())} ambient barcodes with {int(soups[-1].sum())} reads", flush=True)
    del R, C, V

X = sp.vstack(mats).tocsr()
del mats
obs = pd.concat(obs_l, ignore_index=True)
sym = genes[1].astype(str).to_numpy()
soup = np.vstack(soups)
print("nuclei", X.shape[0], flush=True)


def gidx(g):
    w = np.where(sym == g)[0]
    assert len(w) == 1, g
    return int(w[0])


# marker reads per lineage and typing
lin = pd.DataFrame({L: np.asarray(X[:, [gidx(g) for g in gl]].sum(axis=1)).ravel() for L, gl in MARKERS_HS.items()})
obs["label"] = type_nuclei(lin).to_numpy()
obs["label_strict"] = type_nuclei(lin, share=STRICT_SHARE, margin=STRICT_MARGIN).to_numpy()
print(obs.label.value_counts().to_string(), flush=True)

# typing check: mean CP10K of each lineage's markers within each label (primary rule)
cp = lin.div(obs.total.to_numpy(), axis=0) * 1e4
chk = cp.groupby(obs.label.to_numpy()).mean()
chk.insert(0, "n_nuclei", obs.label.value_counts().reindex(chk.index).to_numpy())
chk = chk.reset_index().rename(columns={"index": "label"})
wtsv(chk, "miranda_typing.tsv")

# pool x label pseudobulks (all genes) for both rules
keys, pb, ncell = [], [], []
for rule in ["label", "label_strict"]:
    for (p, lab), idx in obs.groupby(["pool", rule]).indices.items():
        if lab == "unassigned":
            continue
        keys.append(f"{rule}|{p}|{lab}")
        pb.append(np.asarray(X[idx].sum(axis=0)).ravel())
        ncell.append(len(idx))
pb = np.vstack(pb)
np.savez_compressed(WORK / "miranda_pseudobulk.npz", counts=pb.astype(np.float32), keys=np.array(keys), ncell=np.array(ncell),
                    soup=soup.astype(np.float32), genes=sym)

# focus table: the bet's gene in every pool x cell type, raw and ambient-corrected
gi = gidx(GENE)
out = []
for key, c, n in zip(keys, pb, ncell):
    rule, p, lab = key.split("|")
    p = int(p)
    lib = c.sum()
    sf = soup[p - 1] / soup[p - 1].sum()
    rho, cc = np.nan, c
    if lab in NOT_EXPRESSED_HS:
        rho, cc = rho_and_corrected(c, lib, sf, [gidx(g) for g in NOT_EXPRESSED_HS[lab]])
    pos = obs[(obs.pool == p) & (obs[rule] == lab)].index.to_numpy()
    npos = int((X[pos, gi].toarray().ravel() > 0).sum())
    out.append(dict(rule="primary" if rule == "label" else "strict", pool=p, group=pools.set_index("pool").group[p], cell=lab,
                    n_nuclei=n, lib=lib, gene=GENE, reads=c[gi], cpm=1e6 * c[gi] / lib, ambient_cpm=1e6 * sf[gi], rho=rho,
                    corrected_cpm=1e6 * cc[gi] / cc.sum(), n_positive=npos))
F = pd.DataFrame(out).sort_values(["rule", "pool", "cell"]).reset_index(drop=True)
wtsv(F, "miranda_pool_celltype.tsv")
pools["n_nuclei"] = obs.groupby("pool").size().reindex(pools.pool).to_numpy()
pools["ambient_reads"] = soup.sum(axis=1).astype(np.int64)
pools["ambient_cpm_gene"] = 1e6 * soup[:, gi] / soup.sum(axis=1)
wtsv(pools[["pool", "gsm", "group", "n_nuclei", "ambient_reads", "ambient_cpm_gene"]], "miranda_pools.tsv")
print("done", f"{time.time() - t0:.0f}s", flush=True)

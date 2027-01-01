"""Type and pseudobulk the Sarvari et al. 2021 mouse epididymal fat snRNA-seq (GEO GSE160729), a second mouse data set.

Six samples (three on a low-fat and three on a high-fat diet). Nuclei are the barcodes on the authors' quality-control
list (qc.txt); barcodes with 5 to 100 reads that are not on it form each sample's ambient profile. Gene identifiers
(Ensembl) are mapped to symbols with the Emont et al. mouse feature table. Nuclei are typed by marker genes
(common.type_nuclei) and summed into sample x cell type pseudobulks.

    python3 analysis/cb1-fat-pericytes/03_sarvari.py

Writes WORK/sarvari_pseudobulk.npz, RES/sarvari_sample_celltype.tsv and RES/sarvari_typing.tsv. Memory about 4 GB.
"""
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import (DL, WORK, GENE, MARKERS_MM, NOT_EXPRESSED_MM, read_mtx_stream, rho_and_corrected, type_nuclei, wtsv)

t0 = time.time()
G = DL / "gse160729"
SAMPLES = [("GSM4878207", "LFD_E1"), ("GSM4878208", "LFD_E2"), ("GSM4878209", "LFD_E3"),
           ("GSM4878210", "HFD_E1"), ("GSM4878211", "HFD_E2"), ("GSM4878212", "HFD_E3")]
mf = pd.read_csv(DL / "gse176171" / "GSE176171_Mm10X.counts.features.tsv.gz", sep="\t", header=None)
id2sym = dict(zip(mf[0].str.split(".").str[0], mf[1].astype(str)))
GN = {s: pd.read_csv(G / f"{g}_{s}.genes.txt.gz", header=None)[0].astype(str).to_numpy() for g, s in SAMPLES}
ids = np.array(sorted(set().union(*[set(v) for v in GN.values()])))
gpos = {x: i for i, x in enumerate(ids)}
sym = np.array([id2sym.get(i, i) for i in ids])
print("genes (union of samples)", len(ids), flush=True)

mats, obs_l, soups = [], [], []
for g, s in SAMPLES:
    remap = np.array([gpos[x] for x in GN[s]], dtype=np.int64)
    qc = set(pd.read_csv(G / f"{g}_{s}.qc.txt.gz", header=None)[0].astype(str))
    bc = pd.read_csv(G / f"{g}_{s}.barcodes.txt.gz", header=None)[0].astype(str).to_numpy()
    R, C, V = [], [], []
    for (nr, nc, nnz), r, c, v in read_mtx_stream(G / f"{g}_{s}.mtx.gz", nrows_expected=len(GN[s])):
        assert nc == len(bc)
        R.append(remap[r].astype(np.int32)); C.append(c.astype(np.int32)); V.append(v.astype(np.int32))
    R = np.concatenate(R); C = np.concatenate(C); V = np.concatenate(V)
    tot = np.bincount(C, weights=V, minlength=nc)
    keep = np.isin(bc, list(qc))
    amb = (tot >= 5) & (tot <= 100) & ~keep
    soups.append(np.bincount(R[amb[C]], weights=V[amb[C]], minlength=len(ids)))
    newc = np.full(nc, -1, dtype=np.int64)
    newc[keep] = np.arange(keep.sum())
    k = keep[C]
    mats.append(sp.csr_matrix((V[k].astype(np.float32), (newc[C[k]], R[k])), shape=(int(keep.sum()), len(ids))))
    obs_l.append(pd.DataFrame({"sample": s, "diet": s[:3], "total": tot[keep]}))
    print(f"[{time.time() - t0:.0f}s] {s}: {int(keep.sum())} of {len(qc)} listed nuclei; {int(amb.sum())} ambient barcodes", flush=True)

X = sp.vstack(mats).tocsr()
obs = pd.concat(obs_l, ignore_index=True)
soup = np.vstack(soups)


def gidx(gn):
    w = np.where(sym == gn)[0]
    return int(w[0]) if len(w) == 1 else None


lin = pd.DataFrame({L: np.asarray(X[:, [i for i in (gidx(x) for x in gl) if i is not None]].sum(axis=1)).ravel()
                    for L, gl in MARKERS_MM.items()})
obs["label"] = type_nuclei(lin).to_numpy()
print(obs.label.value_counts().to_string(), flush=True)
cp = lin.div(obs.total.to_numpy(), axis=0) * 1e4
chk = cp.groupby(obs.label.to_numpy()).mean()
chk.insert(0, "n_nuclei", obs.label.value_counts().reindex(chk.index).to_numpy())
wtsv(chk.reset_index().rename(columns={"index": "label"}), "sarvari_typing.tsv")

gene = GENE[0] + GENE[1:].lower()
gi = gidx(gene)
keys, pb, ncell, out = [], [], [], []
for (s, lab), idx in obs.groupby(["sample", "label"]).indices.items():
    if lab == "unassigned":
        continue
    c = np.asarray(X[idx].sum(axis=0)).ravel()
    keys.append(f"{s}|{lab}"); pb.append(c); ncell.append(len(idx))
    si = [x[1] for x in SAMPLES].index(s)
    sf = soup[si] / soup[si].sum()
    lib = c.sum()
    rho, cc = np.nan, c
    if lab in NOT_EXPRESSED_MM:
        rho, cc = rho_and_corrected(c, lib, sf, [i for i in (gidx(x) for x in NOT_EXPRESSED_MM[lab]) if i is not None])
    npos = int((X[idx, gi].toarray().ravel() > 0).sum())
    out.append(dict(sample=s, diet=s[:3], cell=lab, n_nuclei=len(idx), lib=lib, gene=gene, reads=c[gi], cpm=1e6 * c[gi] / lib,
                    ambient_cpm=1e6 * sf[gi], rho=rho, corrected_cpm=1e6 * cc[gi] / cc.sum(), n_positive=npos))
np.savez_compressed(WORK / "sarvari_pseudobulk.npz", counts=np.vstack(pb).astype(np.float32), keys=np.array(keys),
                    ncell=np.array(ncell), soup=soup.astype(np.float32), genes=sym)
F = pd.DataFrame(out).sort_values(["sample", "cell"]).reset_index(drop=True)
wtsv(F, "sarvari_sample_celltype.tsv")
print("done", f"{time.time() - t0:.0f}s", flush=True)

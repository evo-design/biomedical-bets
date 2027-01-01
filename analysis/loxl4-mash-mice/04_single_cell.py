"""Which liver cell lineage carries LOXL4 in human and mouse single-cell data.

Human: GSE136103 (Ramachandran et al. 2019), CD45-negative non-parenchymal cells of healthy and cirrhotic livers.
Mouse: GSE129516 (Xiong et al. 2019), non-parenchymal cells of chow-fed and NASH-diet mice.
Cells with at least 300 detected genes are normalized to 10,000 counts and log1p-transformed; each lineage score is
the mean over its marker genes of the per-gene z score across cells, and a cell takes the highest-scoring lineage when
that score exceeds 0.5 and leads the next by more than 0.25 (otherwise "ambiguous"). Detection = at least one count.
Writes results/sc_lineage_summary.tsv (aggregates only).
"""
import gzip
import io
import re
import tarfile

import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp

from common import DL, RES

LIN_H = {"mesenchyme": ["PDGFRB", "COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "RGS5", "ACTA2"],
         "endothelial": ["PECAM1", "CLEC4G", "VWF", "CDH5", "STAB2", "FCN3"],
         "cholangiocyte": ["KRT19", "KRT7", "EPCAM", "SOX9"],
         "hepatocyte": ["ALB", "APOA1", "TTR", "HP", "SERPINA1"],
         "myeloid": ["CD68", "CD163", "C1QA", "LYZ"],
         "lymphoid": ["CD3E", "NKG7", "GZMA", "MS4A1", "CD79A"]}
LIN_M = {k: [g[0] + g[1:].lower() for g in v] for k, v in LIN_H.items()}
LIN_M["endothelial"] = ["Pecam1", "Clec4g", "Vwf", "Cdh5", "Stab2", "Fcgr2b"]
GENES_H = ["LOXL4", "LOXL1", "LOXL2", "LOX", "LOXL3", "COL1A1", "PDGFRB", "PECAM1", "KRT19", "CD68"]
GENES_M = [g[0] + g[1:].lower() for g in GENES_H]


def make_unique(names):
    seen, out = {}, []
    for n in names:
        if n in seen:
            seen[n] += 1
            out.append(f"{n}-{seen[n]}")
        else:
            seen[n] = 0
            out.append(n)
    return out


def concat_inner(parts):
    """parts: list of (csr cells x genes, gene list, obs DataFrame). Inner join on genes, in the first part's order."""
    common = set(parts[0][1])
    for _, g, _ in parts[1:]:
        common &= set(g)
    genes = [g for g in parts[0][1] if g in common]
    mats, obs = [], []
    for X, g, o in parts:
        idx = pd.Index(g).get_indexer(genes)
        mats.append(X[:, idx])
        obs.append(o)
    return sp.vstack(mats).tocsr(), genes, pd.concat(obs)


def assign_and_summarize(X, genes, obs, lin, report_genes, species):
    ngenes = np.asarray((X > 0).sum(axis=1)).ravel()
    keep = ngenes >= 300
    X, obs = X[keep], obs.loc[keep].copy()
    lib = np.asarray(X.sum(axis=1)).ravel()
    Xn = sp.diags(1e4 / lib) @ X
    Xn = Xn.tocsr()
    Xn.data = np.log1p(Xn.data)
    gi = {g: i for i, g in enumerate(genes)}
    scores = {}
    for name, gs in lin.items():
        cols = [gi[g] for g in gs if g in gi]
        D = Xn[:, cols].toarray()
        scores[name] = ((D - D.mean(axis=0)) / (D.std(axis=0) + 1e-6)).mean(axis=1)
    S = pd.DataFrame(scores, index=obs.index)
    srt = np.sort(S.values, axis=1)
    top, second = srt[:, -1], srt[:, -2]
    best = S.columns[S.values.argmax(axis=1)]
    obs["lineage"] = np.where((top > 0.5) & (top - second > 0.25), best, "ambiguous")
    rows = []
    R = X[:, [gi[g] for g in report_genes]].toarray()
    for (ln, cond), idx in obs.groupby(["lineage", "cond"]).indices.items():
        r = dict(species=species, lineage=ln, cond=cond, n_cells=len(idx), n_samples=obs.iloc[idx]["sample"].nunique())
        for j, g in enumerate(report_genes):
            r[f"frac_{g}"] = float((R[idx, j] > 0).mean())
        rows.append(r)
    print(species, obs.groupby(["cond", "lineage"]).size().to_dict(), flush=True)
    return rows


rows = []

# ---------- mouse GSE129516: one dense CSV per sample
parts = []
with tarfile.open(DL / "sc" / "GSE129516_RAW.tar") as tf:
    for mem in sorted(tf.getmembers(), key=lambda x: x.name):
        smp = re.search(r"(chow\d|nash\d)", mem.name).group(1)
        df = pd.read_csv(io.BytesIO(tf.extractfile(mem).read()), compression="gzip", index_col=0)
        if df.shape[0] > df.shape[1] or "Alb" in df.index:
            df = df.T
        genes = make_unique([str(x) for x in df.columns])
        obs = pd.DataFrame({"sample": smp, "cond": "NASH" if smp.startswith("nash") else "chow"},
                           index=[f"{smp}_{c}" for c in df.index])
        parts.append((sp.csr_matrix(df.values.astype(np.float32)), genes, obs))
        print("mouse", smp, df.shape, flush=True)
X, genes, obs = concat_inner(parts)
del parts
rows += assign_and_summarize(X, genes, obs, LIN_M, GENES_M, "mouse")
del X

# ---------- human GSE136103: 10x matrices, CD45-negative fractions only
parts = []
with tarfile.open(DL / "sc" / "GSE136103_RAW.tar") as tf:
    names = tf.getnames()
    groups = {}
    for n in names:
        if "cd45-" not in n.lower():
            continue
        key = re.sub(r"_(barcodes|genes|features|matrix)\.(tsv|mtx)\.gz$", "", n)
        groups.setdefault(key, {})[re.search(r"(barcodes|genes|features|matrix)", n).group(1)] = n
    for key in sorted(groups):
        f = groups[key]
        if not ({"barcodes", "matrix"} <= set(f) and ({"genes", "features"} & set(f))):
            raise RuntimeError(f"incomplete 10x files for {key}: {f}")
        mtx = sp.csr_matrix(sio.mmread(io.BytesIO(gzip.decompress(tf.extractfile(f["matrix"]).read()))).T)
        gfile = f.get("genes", f.get("features"))
        g = pd.read_csv(io.BytesIO(tf.extractfile(gfile).read()), compression="gzip", sep="\t", header=None)
        bcs = pd.read_csv(io.BytesIO(tf.extractfile(f["barcodes"]).read()), compression="gzip", sep="\t", header=None)[0]
        low = key.lower()
        smp = re.search(r"(healthy\d|cirrhotic\d)", low).group(1)
        cond = "cirrhotic" if smp.startswith("cirrhotic") else "healthy"
        obs = pd.DataFrame({"sample": smp, "cond": cond}, index=[f"{key}_{b}" for b in bcs])
        parts.append((mtx.astype(np.float32), make_unique(g[1].astype(str).tolist()), obs))
        print("human", key, mtx.shape, cond, flush=True)
X, genes, obs = concat_inner(parts)
del parts
rows += assign_and_summarize(X, genes, obs, LIN_H, GENES_H, "human")

out = pd.DataFrame(rows).sort_values(["species", "lineage", "cond"])
out.to_csv(RES / "sc_lineage_summary.tsv", sep="\t", index=False, float_format="%.5g")
print("done", flush=True)

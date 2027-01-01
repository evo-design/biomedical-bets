"""Single-cell check: the share of liver cells with at least one SLC6A1 read, in human and mouse liver data from
CELLxGENE (Census 2023-12-15 source h5ads), with SLC6A13 (GAT2), SLC6A12 (BGT1) and ALB for comparison.

For each dataset, cells from donors without disease are kept (Tabula Sapiens: liver cells only). Raw counts are
used (the h5ad raw layer when present). Per dataset, assay, suspension type and cell type the script writes the
number of cells, the share with one or more reads, and the mean counts per 10,000; hepatocytes are summarized again
per donor. Writes results/sc_celltypes.tsv, results/sc_hepatocytes.tsv and results/sc_hepatocyte_donors.tsv."""
import h5py
import numpy as np
import pandas as pd

from common import IN, RES, log

FILES = {  # dataset identifier: (species, label, tissue filter)
    "4546e757-34d0-4d17-be06-538318925fcd": ("mouse", "Tabula Muris Senis, Smart-seq2", None),
    "6202a243-b713-4e12-9ced-c387f8483dea": ("mouse", "Tabula Muris Senis, 10x", None),
    "ddb22b3d-a75c-4dd1-9730-dff7fc8ca530": ("human", "Andrews et al. 2022", None),
    "e84f2780-51e8-4cfa-8aa0-13bbfef677c7": ("human", "Guilliams et al. 2022", None),
    "53d208b0-2cfd-4366-9866-c3c6114081bc": ("human", "Tabula Sapiens", "liver"),
}
TG = {"human": ["SLC6A1", "SLC6A13", "SLC6A12", "ALB"], "mouse": ["Slc6a1", "Slc6a13", "Slc6a12", "Alb"]}


def dec(a):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a])


def col(grp, key):
    g = grp[key]
    if isinstance(g, h5py.Group):
        cats = dec(g["categories"][:])
        codes = g["codes"][:]
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], "NA")
    return dec(g[:]) if g.dtype.kind in "SO" else g[:]


rows, hep_rows, donor_rows = [], [], []
for fid, (sp, label, tfilt) in FILES.items():
    with h5py.File(IN / "cellxgene" / f"{fid}.h5ad", "r") as f:
        obs = f["obs"]
        ct = col(obs, "cell_type")
        tis = col(obs, "tissue")
        assay = col(obs, "assay")
        dis = col(obs, "disease")
        sus = col(obs, "suspension_type") if "suspension_type" in obs else np.array(["NA"] * len(ct))
        don = col(obs, "donor_id")
        grp = f["raw"] if "raw" in f else f
        ng = int(grp["X"].attrs["shape"][1])
        fn = col(grp["var"], "feature_name") if "feature_name" in grp["var"] else col(f["var"], "feature_name")
        if len(fn) != ng:
            raise SystemExit(f"{fid}: feature_name length {len(fn)} != {ng} genes in X")
        fn = np.array([x.split("_ENS")[0] for x in fn])
        X = grp["X"]
        indptr = X["indptr"][:]
        n = len(indptr) - 1
        keep = dis == "normal"
        if tfilt:
            keep &= tis == tfilt
        log(fid, sp, "cells", n, "kept", int(keep.sum()), pd.Series(assay[keep]).value_counts().to_dict(),
            pd.Series(sus[keep]).value_counts().to_dict())
        gidx = {}
        for g in TG[sp]:
            hit = np.where(fn == g)[0]
            if len(hit) != 1:
                raise SystemExit(f"{fid}: gene {g} found {len(hit)} times")
            gidx[g] = int(hit[0])
        cpos = {c: i for i, c in enumerate(gidx.values())}
        names = list(gidx)
        tot = np.zeros(n)
        G = np.zeros((n, len(names)), dtype=np.float32)
        CH = 20000
        for s0 in range(0, n, CH):
            s1 = min(n, s0 + CH)
            if not keep[s0:s1].any():
                continue
            a, b = indptr[s0], indptr[s1]
            ind = X["indices"][a:b]
            dat = X["data"][a:b].astype(np.float64)
            rowid = np.repeat(np.arange(s0, s1), np.diff(indptr[s0:s1 + 1]))
            tot[s0:s1] = np.bincount(rowid - s0, weights=dat, minlength=s1 - s0)
            sel = np.isin(ind, list(cpos))
            if sel.any():
                np.add.at(G, (rowid[sel], np.array([cpos[c] for c in ind[sel]])), dat[sel])
        ok = keep & (tot > 0)
        df = pd.DataFrame({"ct": ct, "assay": assay, "sus": sus, "donor": don})[ok].reset_index(drop=True)
        Gk = G[ok]
        cp = Gk / tot[ok][:, None] * 1e4
        for (c, a_, s_), idx in df.groupby(["ct", "assay", "sus"]).indices.items():
            if len(idx) < 30:
                continue
            for j, g in enumerate(names):
                rows.append(dict(dataset=fid[:8], label=label, species=sp, cell_type=c, assay=a_, suspension=s_,
                                 n_cells=len(idx), gene=g.upper(), frac=float((Gk[idx, j] > 0).mean()),
                                 mean_cp10k=float(cp[idx, j].mean())))
        hep = df.ct.str.contains("hepatocyte", case=False).values
        if not hep.any():
            raise SystemExit(f"{fid}: no hepatocytes")
        hidx_all = np.where(hep)[0]
        for (a_, s_), idx in df.iloc[hidx_all].groupby(["assay", "sus"]).indices.items():
            idx = hidx_all[idx]
            for j, g in enumerate(names):
                hep_rows.append(dict(dataset=fid[:8], label=label, species=sp, assay=a_, suspension=s_, n_cells=len(idx),
                                     n_donors=int(df.donor.iloc[idx].nunique()), gene=g.upper(),
                                     frac=float((Gk[idx, j] > 0).mean()), mean_cp10k=float(cp[idx, j].mean())))
            for d_, didx in df.iloc[idx].groupby("donor").indices.items():
                if len(didx) < 20:
                    continue
                ii = idx[didx]
                for j, g in enumerate(names):
                    donor_rows.append(dict(dataset=fid[:8], label=label, species=sp, assay=a_, suspension=s_,
                                           donor=d_, n_cells=len(ii), gene=g.upper(),
                                           frac=float((Gk[ii, j] > 0).mean())))
    log("done", fid)

pd.DataFrame(rows).to_csv(RES / "sc_celltypes.tsv", sep="\t", index=False, float_format="%.6g")
H = pd.DataFrame(hep_rows)
H.to_csv(RES / "sc_hepatocytes.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(donor_rows).to_csv(RES / "sc_hepatocyte_donors.tsv", sep="\t", index=False, float_format="%.6g")
log(H.round(4).to_string())

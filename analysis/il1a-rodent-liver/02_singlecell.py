"""IL1A by liver cell type in mouse and human single-cell data (CELLxGENE h5ad files, raw counts).

  Mouse  Tabula Muris Senis liver, 10x (7,294 cells) and Smart-seq2 (2,859 cells)
  Human  integrated healthy human liver map (caudate lobe; 29,432 single cells and 43,863 nuclei) and the human liver
         dataset of the liver cell atlas (all cells; 152,535 single cells and 15,063 nuclei)
For every cell: counts per 10,000 (CP10K) = gene count / total count x 10^4. For every dataset, suspension type (cell or
nucleus), and cell type with at least 20 cells: mean CP10K and fraction of cells with at least one count, for IL1A,
IL1B, seven endothelial markers, Kupffer-cell markers, and ALB. Writes results/sc_groups.tsv, and
results/sc_human_endo_donors.tsv (cells and IL1A-positive cells per donor among human sinusoidal endothelial cells).
"""
import h5py
import numpy as np
import pandas as pd

from common import DATA, RES, ENDO_MARKERS

GENES = ["IL1A", "IL1B"] + ENDO_MARKERS + ["CD5L", "VSIG4", "MARCO", "CLEC4F", "ALB"]
FILES = {"mouse_10x": "tms_liver_10x.h5ad", "mouse_smartseq2": "tms_liver_smartseq2.h5ad",
         "human_integrated": "human_liver_integrated.h5ad", "human_atlas": "human_liver_atlas_all_cells.h5ad"}


def dec(a):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a])


def obs_col(f, key):
    g = f["obs"][key]
    if isinstance(g, h5py.Group):
        cats = dec(g["categories"][:])
        codes = g["codes"][:]
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], "NA")
    return dec(g[:])


rows, lsec = [], []
for ds, fn in FILES.items():
    mouse = ds.startswith("mouse")
    with h5py.File(DATA / "cellxgene" / fn, "r") as f:
        grp = f["raw"]
        names = dec(grp["var"]["feature_name"][:]) if not isinstance(grp["var"]["feature_name"], h5py.Group) \
            else obs_col({"obs": grp["var"]}, "feature_name")
        want = {g: (g[0] + g[1:].lower() if mouse else g) for g in GENES}
        cols = {}
        for g, sym in want.items():
            hit = np.where(names == sym)[0]
            if len(hit) == 1:
                cols[g] = int(hit[0])
            elif g in ("IL1A", "IL1B"):
                raise ValueError(f"{ds}: {sym} found {len(hit)} times")
            else:
                print(f"WARNING {ds}: {sym} found {len(hit)} times; skipped", flush=True)
        Xg = grp["X"]
        indptr = Xg["indptr"][:]
        n = len(indptr) - 1
        tot = np.zeros(n)
        G = np.zeros((n, len(cols)))
        colidx = np.array(list(cols.values()))
        step = 20000
        for a in range(0, n, step):
            b = min(n, a + step)
            p0, p1 = indptr[a], indptr[b]
            dat = Xg["data"][p0:p1]
            ind = Xg["indices"][p0:p1]
            if not np.all(dat == np.round(dat)):
                raise ValueError(f"{ds}: raw/X holds non-integer values")
            rid = np.repeat(np.arange(b - a), np.diff(indptr[a:b + 1]))
            tot[a:b] = np.bincount(rid, weights=dat, minlength=b - a)
            for k, c in enumerate(colidx):
                m = ind == c
                G[a + rid[m], k] = dat[m]
        ct = obs_col(f, "cell_type")
        su = obs_col(f, "suspension_type")
        age = obs_col(f, "development_stage")
        dis = obs_col(f, "disease")
        donor = obs_col(f, "donor_id")
    assert (dis == "normal").all(), ds
    ok = tot > 0
    cp = G / np.where(ok, tot, 1)[:, None] * 1e4
    df = pd.DataFrame({"cell_type": ct, "suspension": su, "age": age})
    for (c, s), ii in df[ok].groupby(["cell_type", "suspension"]).indices.items():
        ii = df[ok].index.values[ii]
        if len(ii) < 20:
            continue
        for k, g in enumerate(cols):
            rows.append({"dataset": ds, "suspension": s, "cell_type": c, "n_cells": len(ii), "gene": g,
                         "mean_cp10k": cp[ii, k].mean(), "frac_detected": (G[ii, k] > 0).mean()})
    if mouse:  # adult-only check: drop 1-month-old mice
        adult = ok & (df.age.values != "4-week-old stage")
        for c, ii in df[adult].groupby("cell_type").indices.items():
            ii = df[adult].index.values[ii]
            if len(ii) < 20:
                continue
            k = list(cols).index("IL1A")
            rows.append({"dataset": ds + "_3mo_plus", "suspension": "cell", "cell_type": c, "n_cells": len(ii),
                         "gene": "IL1A", "mean_cp10k": cp[ii, k].mean(), "frac_detected": (G[ii, k] > 0).mean()})
    if not mouse:  # donors behind the human sinusoidal endothelial groups
        k = list(cols).index("IL1A")
        endo = ok & np.isin(ct, ["endothelial cell of pericentral hepatic sinusoid", "endothelial cell"])
        if not endo.any():
            raise ValueError(f"{ds}: no sinusoidal endothelial cells found")
        e = pd.DataFrame({"cell_type": ct[endo], "suspension": su[endo], "donor_id": donor[endo], "age": age[endo],
                          "pos": G[endo, k] > 0})
        for (c, s_, d, a_), q in e.groupby(["cell_type", "suspension", "donor_id", "age"]):
            lsec.append({"dataset": ds, "suspension": s_, "cell_type": c, "donor_id": d, "age": a_,
                         "n_cells": len(q), "n_il1a_pos": int(q.pos.sum())})
    print(ds, "cells", n, "with counts", int(ok.sum()), flush=True)
R = pd.DataFrame(rows)
R.to_csv(RES / "sc_groups.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(lsec).to_csv(RES / "sc_human_endo_donors.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(R[R.gene == "IL1A"].sort_values(["dataset", "suspension", "mean_cp10k"]).round(4).to_string(index=False))
print("DONE", flush=True)

"""Alpha-, beta-, and delta-cell pseudobulks of cytokine-treated human islet single-cell RNA-seq.

    python 02_singlecell.py

GSE218316: five hashtag-multiplexed libraries (three donors; 24 h or 72 h); cells keep the authors' condition and
cell-type labels (metadata_percell), matched to the library barcodes.
GSE251730: three islet preparations, untreated, 6 h, or 18 h of interleukin-1 beta plus interferon gamma. The deposit
has no cell labels, so cells with at least 1,000 counts are typed by their largest hormone RNA (GCG, INS, SST, or PPY,
as a share of the cell's counts), kept if that hormone is at least 1% of the counts and at least 3 times the next.
For each library x condition x cell type, counts of the genes below and of all genes (Gene Expression features only,
without hashtag counts) are summed. A change is
log2((treated counts + 0.5) / treated total x 1e6) minus the same for the untreated cells of the same library or
preparation.

Writes results/sc_pseudobulk.tsv and results/sc_contrasts.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
DL = DATA / "islet-cytokine-sstr2" / "dl" / "geo"
KEY = ["GPR119", "SSTR2", "GCG", "INS", "SST", "ARX", "IRF1", "STAT1", "CXCL10"]
rows = []


def load10x(prefix):
    m = scipy.io.mmread(f"{prefix}matrix.mtx.gz").tocsc()   # genes x cells
    f = pd.read_csv(f"{prefix}features.tsv.gz", sep="\t", header=None)
    b = pd.read_csv(f"{prefix}barcodes.tsv.gz", sep="\t", header=None)[0].str.replace("-1$", "", regex=True)
    sym = f[1].values if f.shape[1] > 1 else f[0].values
    if m.shape != (len(sym), len(b)):
        raise SystemExit(f"{prefix}: matrix shape {m.shape} does not match features and barcodes")
    # four GSE218316 libraries also hold hashtag (Antibody Capture) rows; they are not RNA and must not enter the
    # per-million totals, so only Gene Expression rows are kept
    if f.shape[1] > 2:
        ge = (f[2] == "Gene Expression").values
        if not ge.any():
            raise SystemExit(f"{prefix}: no Gene Expression features")
        m, sym = m[ge, :], sym[ge]
    return m, sym, b.values


def pseudobulk(name, sample, cond, ctype, m, sym, cols):
    sub = m[:, cols]
    tot = float(sub.sum())
    s = np.asarray(sub.sum(axis=1)).ravel()
    d = dict(dataset=name, sample=sample, condition=cond, celltype=ctype, cells=len(cols), umi=tot)
    idx = pd.Series(np.arange(len(sym)), index=sym)
    idx = idx[~idx.index.duplicated()]
    for g in KEY:
        if g not in idx.index:
            raise SystemExit(f"{name} {sample}: {g} missing from features")
        d[f"{g}_counts"] = float(s[idx[g]])
    rows.append(d)


# ---------------------------------------------------------------- GSE218316 (authors' labels)
meta = pd.read_csv(DL / "GSE218316" / "GSE218316_metadata_percell.csv.gz", index_col=0)
LIB = {"B1": "GSM6740278_D1_24h", "B2": "GSM6740279_D2_24h", "B3": "GSM6740280_D2_72h", "B4": "GSM6740282_D3_24h",
       "B5": "GSM6740283_D3_72h"}
for bk, g in LIB.items():
    m, sym, bc = load10x(str(DL / "GSE218316" / f"{g}_"))
    mm = meta[meta.index.str.startswith(bk + "_")].copy()
    mm["bc"] = mm.index.str.split("_").str[1]
    pos = pd.Series(np.arange(len(bc)), index=bc)
    mm = mm[mm.bc.isin(pos.index)]
    if len(mm) == 0:
        raise SystemExit(f"GSE218316 {g}: no labeled cells matched the library barcodes")
    print("GSE218316", g, "library cells", len(bc), "labeled cells matched", len(mm), flush=True)
    for (cond, ct), x in mm.groupby(["Condition", "Celltype"]):
        if ct in ("Alpha", "Beta", "Delta"):
            pseudobulk("GSE218316", g.split("_", 1)[1], cond, ct.lower(), m, sym, pos[x.bc].values)

# ---------------------------------------------------------------- GSE251730 (hormone-based typing)
COND = {"S1": "Untreated", "S4": "6h_IL1b+IFNg", "S6": "18h_IL1b+IFNg"}
for base in ["GSM7986587_Rep1_S1", "GSM7986590_Rep1_S4", "GSM7986591_Rep1_S6", "GSM7986594_Rep2_S1",
             "GSM7986597_Rep2_S4", "GSM7986599_Rep2_S6", "GSM7986602_Rep3_S1", "GSM7986605_Rep3_S4",
             "GSM7986607_Rep3_S6"]:
    _, rep, s = base.split("_")
    m, sym, bc = load10x(str(DL / "GSE251730" / f"{base}_"))
    idx = pd.Series(np.arange(len(sym)), index=sym)
    idx = idx[~idx.index.duplicated()]
    tot = np.asarray(m.sum(axis=0)).ravel()
    M = np.vstack([np.asarray(m[idx[k], :].todense()).ravel() / np.maximum(tot, 1) for k in ["GCG", "INS", "SST", "PPY"]])
    top = M.argmax(0)
    frac = M.max(0)
    srt = np.sort(M, 0)
    ratio = srt[-1] / np.maximum(srt[-2], 1e-9)
    lab = np.array(["alpha", "beta", "delta", "pp"])[top]
    ok = (tot >= 1000) & (frac >= 0.01) & (ratio >= 3)
    print("GSE251730", base, COND[s], "cells", m.shape[1], "typed", {t: int(((lab == t) & ok).sum())
                                                                     for t in ["alpha", "beta", "delta"]}, flush=True)
    for t in ["alpha", "beta", "delta"]:
        cols = np.where((lab == t) & ok)[0]
        if len(cols):
            pseudobulk("GSE251730", rep, COND[s], t, m, sym, cols)

pb = pd.DataFrame(rows)
pb.to_csv(R / "sc_pseudobulk.tsv", sep="\t", index=False)


# ---------------------------------------------------------------- treated vs untreated, same library or preparation
def contrast(ds, ctrl, trt):
    x = pb[pb.dataset == ds]
    out = []
    for ct in ["alpha", "beta", "delta"]:
        for s in sorted(x["sample"].unique()):
            c = x[(x["sample"] == s) & (x.condition == ctrl) & (x.celltype == ct)]
            t = x[(x["sample"] == s) & (x.condition == trt) & (x.celltype == ct)]
            if len(c) != 1 or len(t) != 1:
                continue
            c, t = c.iloc[0], t.iloc[0]
            r = dict(dataset=ds, sample=s, celltype=ct, contrast=f"{trt} vs {ctrl}", cells_ctrl=int(c.cells),
                     cells_trt=int(t.cells))
            for g in KEY:
                r[f"{g}_cpm_ctrl"] = round(c[f"{g}_counts"] / c.umi * 1e6, 3)
                r[f"{g}_cpm_trt"] = round(t[f"{g}_counts"] / t.umi * 1e6, 3)
                r[f"{g}_l2fc"] = round(np.log2((t[f"{g}_counts"] + 0.5) / t.umi * 1e6)
                                       - np.log2((c[f"{g}_counts"] + 0.5) / c.umi * 1e6), 4)
                r[f"{g}_counts_ctrl"] = int(c[f"{g}_counts"])
                r[f"{g}_counts_trt"] = int(t[f"{g}_counts"])
            out.append(r)
    return pd.DataFrame(out)


con = pd.concat([contrast("GSE218316", "Untreated", "IL1b+IFNg"),
                 contrast("GSE251730", "Untreated", "18h_IL1b+IFNg"),
                 contrast("GSE251730", "Untreated", "6h_IL1b+IFNg")])
con.to_csv(R / "sc_contrasts.tsv", sep="\t", index=False)
for (ds, ct, cn), x in con.groupby(["dataset", "celltype", "contrast"]):
    print(ds, ct, cn, f"n={len(x)}", "SSTR2", round(x.SSTR2_l2fc.median(), 2), f"({(x.SSTR2_l2fc > 0).sum()} up)",
          "IRF1", round(x.IRF1_l2fc.median(), 2))
print("single-cell done")

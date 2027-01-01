"""Raw counts of EREG and an activation gene panel in six CELLxGENE h5ads (four human, two mouse).

For each dataset, writes results/sc_<label>_summary.tsv (per cell type and grouping columns: cells, median counts per
cell, and the fraction of cells with at least one count of each gene) and $BB_DATA/monocyte-ereg-handling/cells/
<label>.parquet (one row per myeloid cell: total counts, panel counts, cell type, grouping columns, donor). Raw counts
come from raw/X when present, else X; the step stops if the matrix is not CSR, holds non-integer values, or lacks EREG.

    python3 analysis/monocyte-ereg-handling/01_singlecell.py [label ...]     # default: all datasets
"""
import json
import sys

import h5py
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import ACT, CELLS, HUMAN, IEG, IN, MOUSE, RES, SC, log


def read_col(grp, name):
    obj = grp[name]
    if isinstance(obj, h5py.Group):
        cats = np.array([c.decode() if isinstance(c, bytes) else str(c) for c in obj["categories"][:]], dtype=object)
        codes = obj["codes"][:]
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], "NA")
    arr = obj[:]
    if arr.dtype.kind in ("S", "O"):
        arr = np.array([a.decode() if isinstance(a, bytes) else a for a in arr], dtype=object)
    return arr


def extract(path, genes):
    h = h5py.File(path, "r")
    mat = "raw/X" if "raw/X" in h else "X"
    vgrp = h["raw/var"] if (mat == "raw/X" and "raw/var" in h) else h["var"]
    X = h[mat]
    enc = X.attrs.get("encoding-type", "")
    enc = enc.decode() if isinstance(enc, bytes) else enc
    if enc != "csr_matrix":
        raise SystemExit(f"{path}: matrix {mat} is {enc}, not CSR")
    names = np.array([str(n) for n in read_col(vgrp, "feature_name")], dtype=object)
    col = {}
    for g in genes:
        hit = np.where(names == g)[0]
        if len(hit) == 0:
            if g.upper() == "EREG":
                raise SystemExit(f"{path}: EREG not found")
            log(f"WARNING {path.name}: {g} not in var; left empty")
            continue
        col[g] = int(hit[0])
    indptr = X["indptr"][:].astype(np.int64)
    n_obs = len(indptr) - 1
    counts = {g: np.zeros(n_obs, np.float32) for g in col}
    total = np.zeros(n_obs)
    row, CH, nonint = 0, 100_000_000, 0
    while row < n_obs:
        end_row = int(np.searchsorted(indptr, indptr[row] + CH, side="right") - 1)
        end_row = min(max(end_row, row + 1), n_obs)
        s, e = int(indptr[row]), int(indptr[end_row])
        data = X["data"][s:e].astype(np.float64)
        ind = X["indices"][s:e]
        nonint += int(np.sum(np.abs(data[:200000] - np.round(data[:200000])) > 1e-6))
        rid = np.repeat(np.arange(end_row - row), np.diff(indptr[row:end_row + 1]))
        total[row:end_row] = np.bincount(rid, weights=data, minlength=end_row - row)
        for g, c in col.items():
            m = ind == c
            if m.any():
                counts[g][row:end_row] = np.bincount(rid[m], weights=data[m], minlength=end_row - row)
        row = end_row
    if nonint:
        raise SystemExit(f"{path}: {nonint} non-integer values; not raw counts")
    log(path.name, mat, "cells", n_obs, "nnz", int(indptr[-1]))
    return h, counts, total


CELLS.mkdir(parents=True, exist_ok=True)
labels = sys.argv[1:] or list(SC)
for label in labels:
    ds, sp, ctcol, extra, focus = SC[label]
    genes = HUMAN if sp == "human" else MOUSE
    h, counts, total = extract(IN / "cellxgene" / f"{ds}.h5ad", genes)
    df = pd.DataFrame({"total": total, "cell_type": read_col(h["obs"], ctcol).astype(str)})
    for c in extra:
        df[c] = read_col(h["obs"], c).astype(str)
    for g in genes:
        df[g.upper()] = counts[g] if g in counts else np.nan
    keys = ["cell_type"] + [c for c in extra if c != "donor_id"]
    rows = []
    for k, g in df.groupby(keys, sort=True):
        k = k if isinstance(k, tuple) else (k,)
        r = dict(zip(keys, k))
        r.update(n=len(g), n_donors=g.donor_id.nunique(), median_total=float(g.total.median()))
        for gn in genes:
            G = gn.upper()
            r[f"F_{G}"] = float((g[G] >= 1).mean()) if g[G].notna().all() else np.nan
        rows.append(r)
    S = pd.DataFrame(rows).sort_values(keys).reset_index(drop=True)
    S.to_csv(RES / f"sc_{label}_summary.tsv", sep="\t", index=False)
    foc = df[df.cell_type.str.contains(focus, regex=True)].reset_index(drop=True)
    foc.to_parquet(CELLS / f"{label}.parquet", index=False)
    log(label, "groups", len(S), "focus cells", len(foc), "EREG-positive cells", int((df.EREG >= 1).sum()), "of", len(df))


# ---------------- EREG and the activation program within human monocytes ----------------
# Cell-level statistics from the per-cell tables above (all three human datasets), written to results/ so that
# 03_numbers.py needs only committed files: quartiles of the activation score, per-donor shares (donors with at least
# 30 monocytes enter the donor statistics), and their summary.
def rnd(x, d=4):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), d)


SETS = [("guilliams", ["monocyte"]), ("onek1k", ["CD14 Mono"]), ("aida", ["CD14+_Monocyte"])]
act_rows, donor_rows, assoc = [], [], {}
for lab, types in SETS:
    d = pd.read_parquet(CELLS / f"{lab}.parquet")
    d = d[d.cell_type.isin(types)].reset_index(drop=True)
    lib = d.total.clip(lower=1)
    d["ACT"] = np.log1p(d[[x for x in ACT if d[x].notna().all()]].sum(axis=1) / lib * 1e4)
    d["IEG"] = np.log1p(d[IEG].sum(axis=1) / lib * 1e4)
    d["pos"] = d.EREG >= 1
    qa = pd.qcut(d.ACT.rank(method="first"), 4, labels=["Q1", "Q2", "Q3", "Q4"])
    fa = d.groupby(qa, observed=True).pos.mean()
    res = {"n": int(len(d)), "pct": rnd(100 * d.pos.mean(), 1),
           "q_pct": {q: rnd(100 * fa[q], 1) for q in fa.index}, "act_genes": [x for x in ACT if d[x].notna().all()]}
    for q in fa.index:
        act_rows.append({"dataset": lab, "quartile": q, "n": int((qa == q).sum()), "ereg_pos_frac": float(fa[q])})
    if lab != "guilliams":
        dc = d
        if lab == "aida":
            # AIDA includes five commercial control donors (donor ids LONZA*) whose cells were processed at two or three
            # of the collection sites. Their cells stay in the cell-level values above; they are left out of the donor
            # statistics (a donor would pool several sites) and summarized by site instead.
            ctrl = d.donor_id.str.startswith("LONZA")
            cs = (d[ctrl].groupby("Country").agg(n_cells=("pos", "size"), n_donors=("donor_id", "nunique"),
                                                  ereg_pos_frac=("pos", "mean"), mean_activation=("ACT", "mean")))
            cs.reset_index().to_csv(RES / "aida_control_donors_by_site.tsv", sep="\t", index=False, float_format="%.6g")
            res["control_donors"] = {"n_donors": int(d[ctrl].donor_id.nunique()), "n_cells": int(ctrl.sum()),
                                     "by_site": {c: {"n_cells": int(v.n_cells), "n_donors": int(v.n_donors),
                                                     "pct": rnd(100 * v.ereg_pos_frac, 1)} for c, v in cs.iterrows()}}
            dc = d[~ctrl]
        dd = dc.groupby("donor_id").agg(n=("pos", "size"), F=("pos", "mean"), ACT=("ACT", "mean"))
        donor_rows.append(dd.reset_index().assign(dataset=lab, kept=lambda x: x.n >= 30))
        n_all = len(dd)
        dd = dd[dd.n >= 30]
        res.update(n_donors_all=int(n_all), n_donors=int(len(dd)), donor_rho_act=rnd(spearmanr(dd.F, dd.ACT).statistic, 2),
                   donor_median_pct=rnd(100 * dd.F.median(), 1), donor_q25_pct=rnd(100 * dd.F.quantile(0.25), 1),
                   donor_q75_pct=rnd(100 * dd.F.quantile(0.75), 1))
        if lab == "aida":
            # the same donor statistics within each collection site (each cohort donor was sampled at one site)
            site = dc.groupby("donor_id").Country.agg(["first", "nunique"])
            if (site["nunique"] != 1).any():
                raise SystemExit("AIDA cohort donor sampled at more than one site")
            dd = dd.join(site["first"].rename("Country"))
            res["donor_rho_act_by_site"] = {c: {"n_donors": int(len(x)), "rho": rnd(spearmanr(x.F, x.ACT).statistic, 2)}
                                            for c, x in dd.groupby("Country")}
    assoc[lab] = res
pd.DataFrame(act_rows).to_csv(RES / "activation_quartiles.tsv", sep="\t", index=False)
(pd.concat(donor_rows)[["dataset", "donor_id", "n", "F", "ACT", "kept"]]
 .rename(columns={"n": "n_monocytes", "F": "ereg_pos_frac", "ACT": "mean_activation"})
 .to_csv(RES / "activation_donors.tsv", sep="\t", index=False, float_format="%.6g"))
(RES / "activation_summary.json").write_text(json.dumps(assoc, indent=1, sort_keys=True))
log("activation summary", {k: v.get("n_donors") for k, v in assoc.items()})

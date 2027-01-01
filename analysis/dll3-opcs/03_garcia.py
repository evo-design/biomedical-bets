#!/usr/bin/env python3
"""Garcia et al. 2022 epilepsy-surgery temporal lobe (GEO GSE173731, 17 patients; tissue away from the focus):
DLL3 detection in OPCs and in other parenchymal nuclei.

The file has no author cell-type labels, so nuclei are typed without DLL3: for each of ten marker sets, the mean of
log1p(CP10K) over its genes; the nucleus takes the highest-scoring set (ties and all-zero scores are unassigned).
DLL3-positive means at least one DLL3 count. The OPC vs other-parenchyma (astrocyte, oligodendrocyte, neuron,
microglia) odds ratio is a Mantel-Haenszel estimate stratified by total-count decile (and quintile), with a 95%
interval from 300 donor-level bootstrap resamples (seed 1).

Inputs: DATA/dll3-opcs/garcia/{cells,meta}.tsv.gz from 03_garcia_extract.R.
Outputs: results/garcia_summary.tsv, results/garcia_celltypes.tsv, results/garcia_donors.tsv,
         results/garcia_deciles.tsv (DLL3-positive fraction of OPCs and other parenchyma in each total-count decile)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
G = DATA / "dll3-opcs" / "garcia"
MK = {"OPC": ["PDGFRA", "VCAN", "CSPG4", "PCDH15", "LHFPL3"], "oligodendrocyte": ["MBP", "PLP1", "MOBP", "ST18", "MOG"],
      "astrocyte": ["GFAP", "AQP4", "SLC1A2", "GJA1", "ALDH1L1"], "neuron": ["SNAP25", "RBFOX3", "SYT1", "NRGN", "GRIN2B"],
      "microglia": ["P2RY12", "CSF1R", "CX3CR1", "C3"], "endothelial": ["CLDN5", "FLT1", "VWF", "PECAM1"],
      "pericyte": ["PDGFRB", "RGS5", "KCNJ8", "ABCC9"], "smooth_muscle": ["ACTA2", "MYH11", "TAGLN"],
      "fibroblast": ["COL1A2", "DCN", "LUM", "CEMIP"], "T_cell": ["CD3E", "PTPRC", "CD247"]}
PAR = ["OPC", "oligodendrocyte", "astrocyte", "neuron", "microglia"]

C = pd.read_csv(G / "cells.tsv.gz", sep="\t")
M = pd.read_csv(G / "meta.tsv.gz", sep="\t")
d = C.merge(M, on="cell", how="left")
if d.PatientID.isna().any():
    raise SystemExit("nuclei without metadata")
d = d[d.total > 0].reset_index(drop=True)
sc = {t: np.log1p(d[gs].to_numpy() / d.total.to_numpy()[:, None] * 1e4).mean(1) for t, gs in MK.items()}
S = pd.DataFrame(sc)
arr = S.to_numpy()
srt = np.sort(arr, 1)
lab = np.array(S.columns)[arr.argmax(1)].astype(object)
lab[(srt[:, -1] <= 0) | (srt[:, -1] == srt[:, -2])] = "unassigned"
d["ctype"] = lab
d["pos"] = d.DLL3 > 0


def mh(pos, grp, strata):
    num = den = 0.0
    for s in np.unique(strata):
        m = strata == s
        a = np.sum(pos[m] & grp[m]); b = np.sum(~pos[m] & grp[m])
        c = np.sum(pos[m] & ~grp[m]); e = np.sum(~pos[m] & ~grp[m])
        n = a + b + c + e
        if n == 0:
            continue
        num += a * e / n
        den += b * c / n
    return num / den if den > 0 else np.inf


rows = []
for q in (10, 5):
    d["stratum"] = pd.qcut(d.total.rank(method="first"), q, labels=False)
    par = d[d.ctype.isin(PAR)]
    opc = (par.ctype == "OPC").to_numpy()
    pos = par.pos.to_numpy()
    strata = par.stratum.to_numpy()
    est = mh(pos, opc, strata)
    rng = np.random.default_rng(1)
    pats = par.PatientID.astype(str).to_numpy()
    up = np.unique(pats)
    where = {p: np.flatnonzero(pats == p) for p in up}
    boots = []
    for _ in range(300):
        idx = np.concatenate([where[p] for p in rng.choice(up, size=len(up), replace=True)])
        boots.append(mh(pos[idx], opc[idx], strata[idx]))
    a = int((pos & opc).sum()); b = int((~pos & opc).sum()); c = int((pos & ~opc).sum()); e = int((~pos & ~opc).sum())
    f_or, f_p = fisher_exact([[a, b], [c, e]])
    rows.append({"strata": q, "n_opc": a + b, "opc_pos": a, "opc_frac": a / (a + b), "other_n": c + e, "other_pos": c,
                 "other_frac": c / (c + e), "fisher_or": f_or, "fisher_p": f_p, "mh_or": est,
                 "boot_lo": float(np.percentile(boots, 2.5)), "boot_hi": float(np.percentile(boots, 97.5)),
                 "n_donors": len(up), "opc_median_total": float(par.total[opc].median()),
                 "other_median_total": float(par.total[~opc].median())})
R = pd.DataFrame(rows)
R.to_csv(RES / "garcia_summary.tsv", sep="\t", index=False, float_format="%.6g")
print(R.T.to_string(), flush=True)
ct = d.groupby("ctype").agg(n=("pos", "size"), pos=("pos", "sum"), median_total=("total", "median")).reset_index()
ct["frac"] = ct.pos / ct.n
ct.sort_values("ctype").to_csv(RES / "garcia_celltypes.tsv", sep="\t", index=False, float_format="%.6g")
print(ct.to_string(), flush=True)
dn = d[d.ctype == "OPC"].groupby("PatientID").agg(n_opc=("pos", "size"), opc_pos=("pos", "sum")).reset_index()
dn["frac"] = dn.opc_pos / dn.n_opc
dn.sort_values("PatientID").to_csv(RES / "garcia_donors.tsv", sep="\t", index=False, float_format="%.6g")
print(dn.to_string(), flush=True)
d["decile"] = pd.qcut(d.total.rank(method="first"), 10, labels=False) + 1
par = d[d.ctype.isin(PAR)].assign(group=lambda x: np.where(x.ctype == "OPC", "OPC", "other parenchyma"))
dec = par.groupby(["decile", "group"]).agg(n=("pos", "size"), pos=("pos", "sum"), median_total=("total", "median")).reset_index()
dec["frac"] = dec.pos / dec.n
dec.to_csv(RES / "garcia_deciles.tsv", sep="\t", index=False, float_format="%.6g")
print(dec.to_string(), flush=True)

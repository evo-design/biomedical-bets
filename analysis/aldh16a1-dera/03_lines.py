"""Step 3: ALDH16A1 and DERA in two cell-line proteomes (CCLE and ProCan, the latter without CCLE patients).

Transcriptome scans in both directions, protein-protein coupling after both RNAs, copy-number versions of the cross
models, and dosage attenuation across the CCLE proteome (Spearman correlation of each gene's copy number with its
RNA minus that with its protein). Also the CCLE line with a homozygous DERA deletion (absolute copy number 0).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

import coabund as cb
from common import CLIENT, CONTROL, PARTNER, PREP, write_tsv

A, D, H = PARTNER, CLIENT, CONTROL
cn_all = pd.read_parquet(PREP / "depmap_cn.parquet")
rows, scans = [], []
for panel in ["CCLE", "ProCan"]:
    meta, R, P, X = cb.lines_panel(panel)
    C = cn_all.reindex(R.index)
    g = lambda df, k: df[k].values.astype(float) if k in df else np.full(len(df), np.nan)
    models = {
        "PP_both_RNAs": (g(P, D), g(P, A), [g(R, D), g(R, A)]),
        "forward": (g(P, D), g(R, A), [g(R, D)]),
        "reverse": (g(P, A), g(R, D), [g(R, A)]),
        "forward_with_cn": (g(P, D), g(R, A), [g(R, D), g(C, A), g(C, D)]),
        "reverse_with_cn": (g(P, A), g(R, D), [g(R, A), g(C, D), g(C, A)]),
        "cn_forward": (g(P, D), g(C, A), [g(R, D), g(C, D)]),        # ALDH16A1 copy number -> DERA protein
        "cn_reverse": (g(P, A), g(C, D), [g(R, A), g(C, A)]),        # DERA copy number -> ALDH16A1 protein
        "cn_negative_control": (g(R, D), g(C, A), [g(C, D)]),        # ALDH16A1 copy number -> DERA RNA
        "cn_own_ALDH16A1_protein": (g(P, A), g(C, A), []),
        "cn_own_DERA_protein": (g(P, D), g(C, D), []),
    }
    for name, (y, x, adj) in models.items():
        n, rho = cb.pcor(y, x, adj, X)
        rows.append([panel, name, n, rho])
    for target, own, partner in [(D, D, A), (A, A, D), (H, H, A)]:
        if target not in P:
            continue
        s, n = cb.scan_rna(P[target].values, R[own].values, R, X, cb.LINE_RNA_MIN, exclude=[own])
        s = s.sort_values(ascending=False, kind="mergesort")
        t = pd.DataFrame({"panel": panel, "protein": target, "rna": s.index, "rho": s.values,
                          "rank": np.arange(1, len(s) + 1), "tested": len(s), "n": n})
        scans.append(t[(t["rank"] <= 10) | t.rna.isin([A, D, H])])
    print(panel, len(meta), flush=True)
write_tsv(pd.DataFrame(rows, columns=["panel", "model", "n", "rho"]), "lines_pair_models.tsv")
write_tsv(pd.concat(scans, ignore_index=True), "lines_scans.tsv")

# ------------------------------------------------------------------ dosage attenuation across the CCLE proteome
meta, R, P, X = cb.lines_panel("CCLE")
C = cn_all.reindex(R.index)
P70 = P.loc[:, P.notna().mean() >= 0.7]
genes = [g for g in P70.columns if g in R.columns and g in C.columns]
out = []
for gname in genes:
    c, r, p = C[gname].values.astype(float), R[gname].values.astype(float), P70[gname].values.astype(float)
    ok1, ok2 = np.isfinite(c) & np.isfinite(r), np.isfinite(c) & np.isfinite(p)
    if ok1.sum() < 50 or ok2.sum() < 50 or np.std(c[ok1]) == 0 or np.std(r[ok1]) == 0 or np.std(p[ok2]) == 0:
        continue
    out.append([gname, spearmanr(c[ok1], r[ok1])[0], spearmanr(c[ok2], p[ok2])[0], int(ok2.sum())])
att = pd.DataFrame(out, columns=["gene", "cn_rna", "cn_prot", "n"]).dropna()
att["attenuation"] = att.cn_rna - att.cn_prot
att["percentile"] = att.attenuation.rank(pct=True) * 100
write_tsv(att.sort_values("gene"), "ccle_attenuation.tsv")
print("attenuation genes", len(att), att[att.gene.isin([A, D, H])].round(3).to_string(index=False))

# ------------------------------------------------------------------ the CCLE line without DERA (absolute copy number 0)
ab = pd.read_parquet(PREP / "depmap_abs_cn.parquet")
lines = R.index
ok = P[D].notna() & P[A].notna()
own_z = lambda v: (v - v.mean()) / v.std()
zD = own_z(P.loc[ok, D])
# ALDH16A1 protein residual after its RNA (ranked) and the covariates
res = cb.residualize(rankdata(P.loc[ok, A].values)[:, None],
                     np.column_stack([X[ok.values], rankdata(R.loc[ok, A].values)]))[:, 0]
zA = pd.Series((res - res.mean()) / res.std(), index=P.index[ok])
deleted = [m for m in lines[ok.values] if m in ab.index and ab.loc[m, D] == 0]
ko = []
for m in deleted:
    ko.append([m, meta.loc[m, "cell_line"], float(ab.loc[m, D]), float(P.loc[m, D]),
               int((P.loc[ok, D] <= P.loc[m, D]).sum()), float(zA[m]), int((zA <= zA[m]).sum()), int(ok.sum())])
# per-line values for the figures: DERA protein (z), ALDH16A1 protein residual (z), and the two protein residuals
# after both RNAs and the covariates (rank scale)
both = (P[D].notna() & P[A].notna() & R[D].notna() & R[A].notna()).values
cov = np.column_stack([X[both], rankdata(R.loc[both, D].values), rankdata(R.loc[both, A].values)])
e = cb.residualize(np.column_stack([rankdata(P.loc[both, D].values), rankdata(P.loc[both, A].values)]), cov)
pp = pd.DataFrame({"dera_resid": e[:, 0], "aldh16a1_resid": e[:, 1]}, index=P.index[both])
per = pd.DataFrame({"dera_protein_z": zD, "aldh16a1_resid_z": zA}).join(pp, how="left")
per["dera_deleted"] = per.index.isin(deleted)
write_tsv(per.sort_values("dera_protein_z").reset_index(drop=True), "ccle_lines_values.tsv")
write_tsv(pd.DataFrame(ko, columns=["model", "cell_line", "DERA_abs_cn", "DERA_protein", "DERA_protein_rank_low",
                                    "ALDH16A1_resid_z", "ALDH16A1_resid_rank_low", "lines"]), "ccle_dera_deleted.tsv")
print("done")

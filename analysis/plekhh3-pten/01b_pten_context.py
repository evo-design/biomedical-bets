#!/usr/bin/env python3
"""Step 01b: lineage-adjusted PTEN-context test of the PLEKHH3 knockout effect (DepMap 24Q4).

Does the small growth benefit of PLEKHH3 knockout disappear in PTEN-deficient lines once lineage and each line's
overall distribution of knockout effects are taken into account?

- One line per patient (the first line of each patient in ModelID order), with complete absolute PTEN copy number,
  damaging-mutation call, PTEN RNA and lineage.
- PTEN-deficient: absolute PTEN copy number 0 or a damaging PTEN mutation; reference: neither. Subsets: deletion only
  (copy number 0), damaging mutation only (copy number above 0), and low PTEN RNA (log2 TPM+1 below 1 against above 3).
- Lineages with at least five lines in the comparison.
- Ordinary least squares of each gene's Chronos effect on the PTEN flag, the line's median and standard deviation of
  all gene effects, and lineage indicators; HC3 standard errors; normal P values; Holm over the 36 tests of the nine
  named genes in the four comparisons.
- Genome-wide placement: the same regression for every gene observed in all lines of the main comparison, ranked by t.
- Sensitivity: require complete data before keeping one line per patient.

Writes results/pten_context.tsv, results/pten_context_genomewide.tsv and results/numbers_01b.json.
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import norm

from common import DEP, DL, FOCAL, RES, read_depmap_matrix

RES.mkdir(exist_ok=True)
GENES = ["PTEN", "PLEKHH3", "PLEKHA1", "TSC1", "TSC2", "SHOC2", "MTOR", "PIK3CB", "HTT"]
MIN_LINEAGE = 5


def one_column(path, symbol):
    """A single gene column of a DepMap wide CSV (header 'SYMBOL (ENTREZ)')."""
    hdr = pd.read_csv(path, nrows=0).columns
    col = [c for c in hdr if str(c).split(" ")[0] == symbol]
    if len(col) != 1:
        raise KeyError(f"{path.name}: {symbol} column not unique: {col}")
    s = read_depmap_matrix(path, usecols=[hdr[0], col[0]])
    if s.index.duplicated().any():
        raise ValueError(f"{path.name}: duplicated ModelID")
    return s[symbol]


ge = read_depmap_matrix(DEP / "CRISPRGeneEffect.csv")
print("gene effect", ge.shape, flush=True)
cn = one_column(DL / "depmap_24q4" / "OmicsAbsoluteCNGene.csv", "PTEN")
mu = one_column(DL / "depmap_24q4" / "OmicsSomaticMutationsMatrixDamaging.csv", "PTEN")
rna = one_column(DEP / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", "PTEN")
mod = pd.read_csv(DEP / "Model.csv", usecols=["ModelID", "PatientID", "OncotreeLineage"]).set_index("ModelID")

v = pd.DataFrame(index=ge.index)
v["patient"] = mod.PatientID.reindex(v.index)
v["group"] = mod.OncotreeLineage.reindex(v.index)
v["cn"] = cn.reindex(v.index)
v["mut"] = mu.reindex(v.index)
v["rna"] = rna.reindex(v.index)
v["med"] = ge.median(axis=1)
v["scale"] = ge.std(axis=1)
print("lines", len(v), "with patient", int(v.patient.notna().sum()), flush=True)


def fit(vv, label):
    vv = vv.copy()
    vv["flag_bad"] = (vv.cn == 0) | (vv.mut > 0)
    out, gw = [], None
    for mark, bad, ok in [("deficient", vv.flag_bad, ~vv.flag_bad),
                          ("deletion", vv.cn == 0, ~vv.flag_bad),
                          ("damaging", (vv.cn > 0) & (vv.mut > 0), ~vv.flag_bad),
                          ("lowRNA", vv.rna < 1, vv.rna > 3)]:
        z = vv[bad | ok].copy()
        z["flag"] = bad.loc[z.index].astype(float)
        z = z[z.groupby("group").flag.transform("size") >= MIN_LINEAGE]
        X = pd.concat([z[["flag", "med", "scale"]], pd.get_dummies(z.group, dtype=float)], axis=1).values
        P = np.linalg.pinv(X)
        lev = np.einsum("ij,ji->i", X, P)
        if lev.max() >= 0.9999:
            raise ValueError(f"{label} {mark}: a line has leverage 1")
        Y = ge.loc[z.index]
        keep = Y.notna().all(axis=0)
        Yv = Y.loc[:, keep].values
        B = P @ Yv
        R = Yv - X @ B
        se = np.sqrt(((P[0][:, None] * R / (1 - lev)[:, None]) ** 2).sum(axis=0))
        coef = B[0]
        t = coef / se
        allg = pd.DataFrame(dict(gene=Y.columns[keep], adjusted=coef, se_hc3=se, t=t, p=2 * norm.sf(np.abs(t))))
        allg["rank_t"] = allg.t.rank(method="min").astype(int)
        if mark == "deficient":
            gw = allg
        for g in GENES:
            r = allg[allg.gene == g].iloc[0]
            out.append(dict(variant=label, comparison=mark, gene=g, n_flag=int(z.flag.sum()),
                            n_ref=int((z.flag == 0).sum()), n_lineages=int(z.group.nunique()),
                            mean_flag=float(Y.loc[z.flag == 1, g].mean()), mean_ref=float(Y.loc[z.flag == 0, g].mean()),
                            adjusted=float(r.adjusted), lo=float(r.adjusted - 1.96 * r.se_hc3),
                            hi=float(r.adjusted + 1.96 * r.se_hc3), t=float(r.t), p=float(r.p),
                            genomewide_rank_t=int(r.rank_t), genomewide_n=int(len(allg))))
    res = pd.DataFrame(out)
    o = res.p.sort_values()
    res.loc[o.index, "holm"] = (o * np.arange(len(o), 0, -1)).cummax().clip(upper=1).values
    return res, gw


# main: one line per patient first (ModelID order), then complete PTEN data
a = v.dropna(subset=["patient"]).drop_duplicates("patient").dropna(subset=["cn", "mut", "group", "rna"])
# sensitivity: complete data first, then one line per patient
b = v.dropna(subset=["patient", "cn", "mut", "group", "rna"]).drop_duplicates("patient")
resA, gwA = fit(a, "main")
resB, gwB = fit(b, "complete_first")
res = pd.concat([resA, resB], ignore_index=True)
res.to_csv(RES / "pten_context.tsv", sep="\t", index=False, float_format="%.6g")
gwA.sort_values(["rank_t", "gene"]).to_csv(RES / "pten_context_genomewide.tsv", sep="\t", index=False,
                                           float_format="%.5g")
pd.set_option("display.width", 250)
print(res.to_string(), flush=True)
print(gwA.sort_values("t").head(20).to_string(), flush=True)

n = {}
for lab, rr in (("main", resA), ("cf", resB)):
    for cmp_ in ("deficient", "deletion", "damaging", "lowRNA"):
        for g in GENES:
            r = rr[(rr.comparison == cmp_) & (rr.gene == g)].iloc[0]
            k = f"ctx_{lab}_{cmp_}_{g}"
            for f in ("adjusted", "lo", "hi", "t", "p", "holm", "mean_flag", "mean_ref"):
                n[f"{k}_{f}"] = float(r[f])
            n[f"{k}_gw_rank"] = int(r.genomewide_rank_t)
        r = rr[rr.comparison == cmp_].iloc[0]
        n[f"ctx_{lab}_{cmp_}_n_flag"] = int(r.n_flag)
        n[f"ctx_{lab}_{cmp_}_n_ref"] = int(r.n_ref)
        n[f"ctx_{lab}_{cmp_}_n_lineages"] = int(r.n_lineages)
n["ctx_n_lines_with_patient"] = int(v.patient.notna().sum())
n["ctx_main_n_complete"] = int(len(a))
n["ctx_gw_n_genes"] = int(len(gwA))
for g in ["PTEN", "MLST8", "PIK3CB", FOCAL, "RICTOR", "PLEKHA1", "TSC1", "TSC2"]:
    r = gwA[gwA.gene == g].iloc[0]
    n[f"ctx_gw_{g}_rank"] = int(r.rank_t)
    n[f"ctx_gw_{g}_t"] = float(r.t)
    n[f"ctx_gw_{g}_adjusted"] = float(r.adjusted)
    n[f"ctx_gw_{g}_lo"] = float(r.adjusted - 1.96 * r.se_hc3)
    n[f"ctx_gw_{g}_hi"] = float(r.adjusted + 1.96 * r.se_hc3)
n["ctx_gw_top10"] = gwA.sort_values(["rank_t", "gene"]).gene.head(10).tolist()
n["ctx_gw_t_q001"] = float(gwA.t.quantile(0.001))
n["ctx_gw_PLEKHH3_bonferroni"] = float(min(1.0, gwA.loc[gwA.gene == FOCAL, "p"].iloc[0] * len(gwA)))
n["ctx_cf_gw_PLEKHH3_rank"] = int(gwB.loc[gwB.gene == FOCAL, "rank_t"].iloc[0])
(RES / "numbers_01b.json").write_text(json.dumps(n, indent=1, sort_keys=True) + "\n")
print("DONE", flush=True)

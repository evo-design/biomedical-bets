#!/usr/bin/env python3
"""Load every cohort once; write per-sample scores, per-cohort contrasts, rank-scale scores and the checks that need
expression matrices.

Outputs (results/):
  cohorts.tsv          per cohort: n, ISG d_raw, d_QC (base model), d_M2 (plus immune and endothelial scores),
                       marker-score contrasts, positive-control contrasts (NPPA, NPPB up; MYH6 down)
  samples_log.tsv.gz   per-sample log-scale scores
  samples_rank.tsv.gz  per-sample within-sample percentile ISG and glucocorticoid scores, per platform family
  family_universe.tsv  rank universe per family
  random_sets_d.tsv.gz d_QC of 1,000 random 12-gene sets in every cohort (negative control for the region analysis)
  penn_checks.tsv      shared MAGNet IDs between GSE141910 and GSE57338; d_QC within each ID prefix; race, age and
                       sex adjustment in GSE141910
"""
import gzip
import time

import numpy as np
import pandas as pd
from scipy import stats

import cohorts as L
from common import (GC, IMM, ISG, END, POS, RES, SEED, SETS, d_qc, d_raw, save_tsv, var_d)

RES.mkdir(parents=True, exist_ok=True)
GZ = {"method": "gzip", "mtime": 0}
t0 = time.time()


def setscore(g, genes, minn):
    pres = [x for x in genes if x in g.index and np.isfinite(g.loc[x].to_numpy(float)).all()]
    if len(pres) < minn:
        return pd.Series(np.nan, index=g.columns), pres
    return g.loc[pres].mean(axis=0), pres


def pct_rank(mat):
    """Within-sample percentile ranks (0-1) of the rows of a feature x sample matrix without missing values."""
    return (mat.rank(axis=0, method="average") - 0.5) / mat.shape[0]


# ---------------------------------------------------------------- load
loaded = {}
for name, (fn, role, fam) in L.LOADERS.items():
    c = fn()
    m = c["meta"]
    nh, nn = int((m.grp == "HF").sum()), int((m.grp == "NF").sum())
    print(f"[{time.time() - t0:5.0f}s] {name}: {c['unit']}; genes {c['gene'].shape[0]}; HF {nh} NF {nn}", flush=True)
    if nh < 3 or nn < 3:
        raise RuntimeError(f"{name}: too few samples (HF {nh}, NF {nn})")
    c["role"], c["family"] = role, fam
    loaded[name] = c

# ---------------------------------------------------------------- per-sample log scores and per-cohort contrasts
rows, crows = [], []
for name, c in loaded.items():
    g, m = c["gene"], c["meta"]
    v = g.to_numpy(float)
    df = pd.DataFrame(index=g.columns)
    df["cohort"], df["role"], df["family"] = name, c["role"], c["family"]
    df["grp"], df["isch"] = m.grp.values, m.isch.values
    df["s_med"] = np.nanmedian(v, axis=0)
    df["s_iqr"] = np.nanpercentile(v, 75, axis=0) - np.nanpercentile(v, 25, axis=0)
    npres = {}
    for s, (genes, minn) in SETS.items():
        sc, pres = setscore(g, genes, minn)
        df[s] = sc.values
        npres[s] = len(pres)
    for gn in POS:
        df[gn] = g.loc[gn].values if gn in g.index else np.nan
    df.index.name = "sample"
    rows.append(df.reset_index())
    hf = (df.grp == "HF").to_numpy(float)
    n1, n0 = int(hf.sum()), int((1 - hf).sum())
    isg = df.isg.to_numpy(float)
    r = dict(cohort=name, role=c["role"], family=c["family"], unit=c["unit"], n_hf=n1, n_nf=n0,
             n_isg=npres["isg"], n_imm=npres["imm"], n_endo=npres["endo"], n_gc=npres["gc"],
             d_raw=d_raw(isg[hf == 1], isg[hf == 0]))
    r["d_qc"], r["p_qc"] = d_qc(isg, hf, df.s_med, df.s_iqr)
    r["v_qc"] = float(var_d(r["d_qc"], n1, n0))
    if df.imm.notna().all() and df.endo.notna().all():
        r["d_m2"], r["p_m2"] = d_qc(isg, hf, df.s_med, df.s_iqr, extra=(df.imm, df.endo))
    for s in ("imm", "endo", "gc") + tuple(POS):
        x = df[s].to_numpy(float)
        r[f"d_{s}"] = d_raw(x[hf == 1], x[hf == 0]) if np.isfinite(x).all() else np.nan
    crows.append(r)
S = pd.concat(rows, ignore_index=True)
S.to_csv(RES / "samples_log.tsv.gz", sep="\t", index=False, float_format="%.6g", compression=GZ)
C = pd.DataFrame(crows)
save_tsv(C, RES / "cohorts.tsv")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)
print(C[["cohort", "role", "n_hf", "n_nf", "n_isg", "d_raw", "d_qc", "p_qc", "d_m2", "d_imm", "d_NPPA", "d_NPPB",
         "d_MYH6"]].round(3).to_string(), flush=True)

# ---------------------------------------------------------------- within-sample rank scale, per platform family
fam_sets = {f: [n for n, c in loaded.items() if c["family"] == f] for f in ("F1", "F2", "F3c")}
rrows, urows = [], []
present_sets = {"isg": ISG, "gc": GC}
for fam, names in fam_sets.items():
    if fam == "F1":      # probe level: GPL96 probesets (all also on GPL570); a gene's rank is the mean over its probes
        gpl96 = set(L.gpl_map("GPL96"))
        mats = {n: loaded[n]["probe"].loc[[i for i in loaded[n]["probe"].index if i in gpl96]] for n in names}
        idmap = L.gpl_map("GPL96")
        sym_of = lambda ids: pd.Series({i: idmap.get(i) for i in ids})  # noqa: E731
    elif fam == "F2":    # transcript clusters shared by GPL6244 and GPL11532 with the same symbol in both annotations
        mats = {n: loaded[n]["probe"] for n in names}
        a, b = L.gpl_map("GPL6244"), L.gpl_map("GPL11532")
        sym_of = lambda ids: pd.Series({i: (a.get(i) if a.get(i) == b.get(i) else None) for i in ids})  # noqa: E731
    else:
        mats = {n: loaded[n]["gene"] for n in names}
        sym_of = lambda ids: pd.Series(list(ids), index=list(ids))  # noqa: E731
    univ = sorted(set.intersection(*[set(mm.dropna(how="any").index) for mm in mats.values()]))
    sym = sym_of(univ)
    univ = [i for i in univ if sym[i] is not None]
    sym = sym.loc[univ]
    present = {s: [gn for gn in genes if (sym == gn).any()] for s, genes in present_sets.items()}
    urows.append(dict(family=fam, cohorts=",".join(names), universe=len(univ), isg_genes=",".join(present["isg"]),
                      gc_genes=",".join(present["gc"])))
    print(f"{fam}: universe {len(univ)}; ISGs {len(present['isg'])}; GC genes {len(present['gc'])}", flush=True)
    if len(present["isg"]) < 8:
        raise RuntimeError(f"{fam}: only {len(present['isg'])} ISGs in the rank universe")
    for n in names:
        pr = pct_rank(mats[n].loc[univ])
        df = pd.DataFrame(index=pr.columns)
        df["cohort"], df["family"], df["role"] = n, fam, loaded[n]["role"]
        df["grp"] = loaded[n]["meta"].loc[pr.columns, "grp"].values
        for s, genes in present.items():
            per_gene = [pr.loc[sym.index[sym == gn]].mean(axis=0) for gn in genes]
            df[s + "_rank"] = pd.concat(per_gene, axis=1).mean(axis=1).values
        df.index.name = "sample"
        rrows.append(df.reset_index())
R = pd.concat(rrows, ignore_index=True)
R.to_csv(RES / "samples_rank.tsv.gz", sep="\t", index=False, float_format="%.6g", compression=GZ)
save_tsv(pd.DataFrame(urows), RES / "family_universe.tsv")

# ---------------------------------------------------------------- random 12-gene sets (negative control)
shared = set.intersection(*[set(c["gene"].index[np.isfinite(c["gene"].to_numpy(float)).all(axis=1)])
                            for c in loaded.values()])
pool = sorted(shared - set(ISG))
rng = np.random.default_rng(SEED)
NSET = 1000
sets = [sorted(rng.choice(pool, size=len(ISG), replace=False)) for _ in range(NSET)]
print(f"random sets: {NSET} sets of {len(ISG)} genes from {len(pool)} genes present in all cohorts", flush=True)
rs = {}
for name, c in loaded.items():
    g = c["gene"]
    sm = S[S.cohort == name].set_index("sample").loc[g.columns]
    hf = (sm.grp == "HF").to_numpy(float)
    n1, n0 = hf.sum(), (1 - hf).sum()
    X = np.column_stack([np.ones(len(hf)), hf, sm.s_med.to_numpy(float), sm.s_iqr.to_numpy(float)])
    pinv = np.linalg.pinv(X.T @ X)
    gi = {gn: i for i, gn in enumerate(g.index)}
    vals = g.to_numpy(float)
    Y = np.stack([vals[[gi[x] for x in s]].mean(axis=0) for s in sets])          # sets x samples
    B = Y @ X @ pinv.T                                                          # sets x coefficients
    res = Y - B @ X.T
    s2 = (res ** 2).sum(axis=1) / (len(hf) - np.linalg.matrix_rank(X))         # rank, as in common.ols_t
    t = B[:, 1] / np.sqrt(s2 * pinv[1, 1])
    rs[name] = t * np.sqrt(1 / n1 + 1 / n0)
RS = pd.DataFrame(rs)
RS.insert(0, "set", np.arange(NSET))
RS.insert(1, "genes", [",".join(s) for s in sets])
RS.to_csv(RES / "random_sets_d.tsv.gz", sep="\t", index=False, float_format="%.6g", compression=GZ)

# ---------------------------------------------------------------- Penn biobank checks
def series_meta(fn):
    md, _ = L.read_series(L.G + fn, want_table=False)
    ch = L.chars(md)
    ch["title"] = md["!Sample_title"].astype(str).str.split().str[0].values
    ch["gsm"] = md["!Sample_geo_accession"].values
    return ch


a = series_meta("GSE141910_series_matrix.txt.gz")
b = series_meta("GSE57338_series_matrix.txt.gz")
shared_ids = sorted(set(a.title) & set(b.title))
A2, B2 = a.set_index("title"), b.set_index("title")
age_a = pd.to_numeric(A2.loc[shared_ids, "age"], errors="coerce")
age_b = pd.to_numeric(B2.loc[shared_ids].filter(regex="^age").iloc[:, 0], errors="coerce")
sex_a = A2.loc[shared_ids, "sex"].str.lower().str[0]
sex_b = B2.loc[shared_ids].filter(regex="gender|sex").iloc[:, 0].str.lower().str[0]
agree = int(((age_a.values == age_b.values) & (sex_a.values == sex_b.values)).sum())
pc = [dict(check="shared_ids", value=len(shared_ids), note=f"of {len(set(b.title))} GSE57338 and {len(set(a.title))} GSE141910 titles"),
      dict(check="shared_ids_age_sex_agree", value=agree, note="same age and sex in both records"),
      dict(check="shared_frac_of_GSE57338", value=len(shared_ids) / len(set(b.title)), note="")]

# d_QC within each MAGNet ID prefix (C, P)
for nm, md in (("GSE141910", a), ("GSE57338", b)):
    sm = S[S.cohort == nm].copy()
    key = "title" if nm == "GSE141910" else "gsm"
    pref = dict(zip(md[key], md["title"].str[0]))
    sm["prefix"] = sm["sample"].map(pref)
    for p_ in ("C", "P"):
        x = sm[sm.prefix == p_]
        hf = (x.grp == "HF").to_numpy(float)
        dd, pp = d_qc(x.isg, hf, x.s_med, x.s_iqr)
        pc.append(dict(check=f"{nm}_prefix_{p_}_d_qc", value=dd, note=f"HF {int(hf.sum())} NF {int((1 - hf).sum())} p {pp:.3g}"))

# race, age and sex in GSE141910
sm = S[S.cohort == "GSE141910"].set_index("sample").join(A2[["race", "age", "sex"]], how="inner")
sm["age"] = pd.to_numeric(sm["age"], errors="coerce")
sm = sm.dropna(subset=["age"])
hf = (sm.grp == "HF").to_numpy(float)
aa = sm.race.str.contains("African", case=False).astype(float).to_numpy()
male = sm.sex.str.lower().str.startswith("m").astype(float).to_numpy()
for lab, extra in (("base", ()), ("race", (aa,)), ("race_age_sex", (aa, sm.age.to_numpy(float), male))):
    dd, pp = d_qc(sm.isg, hf, sm.s_med, sm.s_iqr, extra=extra)
    pc.append(dict(check=f"GSE141910_adj_{lab}_d_qc", value=dd, note=f"n {len(sm)} p {pp:.3g}"))
for race in ("Caucasian", "African American"):
    x = sm[sm.race == race]
    pc.append(dict(check=f"GSE141910_within_{race.replace(' ', '_')}_d_raw",
                   value=d_raw(x.isg[x.grp == "HF"], x.isg[x.grp == "NF"]),
                   note=f"HF {(x.grp == 'HF').sum()} NF {(x.grp == 'NF').sum()}"))
P = pd.DataFrame(pc)
save_tsv(P, RES / "penn_checks.tsv")
print(P.to_string(), flush=True)
print(f"done in {time.time() - t0:.0f}s", flush=True)

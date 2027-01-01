#!/usr/bin/env python3
"""Pools, meta-regression, control-arm analysis and composition adjustment from the tables written by 01_scores.py.

1. Pools (DerSimonian-Laird): the three Penn datasets; the 19 other cohorts (with Hartung-Knapp interval and 95%
   prediction interval); regional pools (exploratory: US cohorts with documented sites, Europe, Asia).
2. Meta-regression (REML, Knapp-Hartung): the 19 other cohorts plus GSE141910 as the single Penn entry (its datasets
   share hearts), one moderator at a time: region, donor controls, LVAD-core tissue, ischemic fraction, RNA-seq,
   submission year. R2 against the intercept-only model; permutation p for region (5,000 shuffles). A Penn
   indicator added to the region model. Sensitivity: other cohorts only; without the cohorts of uncertain site;
   leave one cohort out; leave one center out, and region labels permuted between centers. Negative control: the
   same region model for 1,000 random 12-gene sets.
3. Control arms on a common scale: within-sample percentile ISG scores, compared only within platform families
   (F1 Affymetrix 3' arrays, F2 Gene ST arrays, F3c count-based RNA-seq). Arm means are centered on the family mean and
   scaled by the pooled within-arm SD. Spearman correlation of cohort d_QC with control-arm and failing-arm levels;
   split-sample check; symmetric-variance simulation null; Penn decomposition (where Penn's excess sits).
4. Composition: d_QC with immune and endothelial marker scores added to the model.
5. Positive controls: NPPA and NPPB up, MYH6 down in failing hearts, per cohort.
"""
import numpy as np
import pandas as pd
from scipy import stats

from common import (HERE, PENN, RES, SEED, diff_test, diff_test_t, dl_pool, metareg, r2_vs_null, save_tsv, var_d,
                    write_json)

rng = np.random.default_rng(SEED)
N = {}
C = pd.read_csv(RES / "cohorts.tsv", sep="\t")
M = pd.read_csv(HERE / "cohort_moderators.tsv", sep="\t")
D = C.merge(M.drop(columns=["role"]), on="cohort", how="left", validate="1:1")
if D.region.isna().any():
    raise RuntimeError("moderators missing for " + ",".join(D.cohort[D.region.isna()]))
OTHER = D[D.role == "other"].cohort.tolist()
assert len(OTHER) == 19 and set(PENN) == set(D.cohort[D.role == "Penn"])
D["v"] = var_d(D.d_qc, D.n_hf, D.n_nf)
D["us"] = (D.region == "US").astype(float)
D["europe"] = (D.region == "Europe").astype(float)
D["asia"] = (D.region == "Asia").astype(float)
D["year5"] = (D.year - 2015) / 5.0
D["penn"] = (D.role == "Penn").astype(float)
for c in ("lvad_core", "isch_frac", "control_donor", "rnaseq"):
    D[c] = pd.to_numeric(D[c], errors="coerce")
Di = D.set_index("cohort")


def pool(names, col="d_qc"):
    x = Di.loc[names]
    return dl_pool(x[col], var_d(x[col], x.n_hf, x.n_nf))


# ---------------------------------------------------------------- 1. pools
P = {}
P["penn3"] = pool(PENN)
P["other19"] = pool(OTHER)
us_doc = D[(D.role == "other") & (D.region == "US") & (D.site_documented == 1)].cohort.tolist()
us_all = D[(D.role == "other") & (D.region == "US")].cohort.tolist()
eu = D[(D.role == "other") & (D.region == "Europe")].cohort.tolist()
asia = D[(D.role == "other") & (D.region == "Asia")].cohort.tolist()
P["us_documented"] = pool(us_doc)
P["us_all"] = pool(us_all)
P["europe"] = pool(eu)
P["asia"] = pool(asia)
prow = []
for k, v in P.items():
    prow.append(dict(pool=k, **{kk: vv for kk, vv in v.items()},
                     cohorts=",".join({"penn3": PENN, "other19": OTHER, "us_documented": us_doc, "us_all": us_all,
                                       "europe": eu, "asia": asia}[k])))
save_tsv(pd.DataFrame(prow), RES / "pools.tsv")
N["pools"] = P
N["n_samples"] = {"penn3": int(Di.loc[PENN, ["n_hf", "n_nf"]].sum().sum()),
                  "other19": int(Di.loc[OTHER, ["n_hf", "n_nf"]].sum().sum()),
                  "all22": int(Di[["n_hf", "n_nf"]].sum().sum())}
N["penn_minus_other19"] = dict(zip(("diff", "p"), diff_test(P["penn3"], P["other19"])))
N["penn_minus_us_documented"] = dict(zip(("diff", "p"), diff_test(P["penn3"], P["us_documented"])))
# small-sample check on the same difference (t with Welch-Satterthwaite degrees of freedom; k = 3 and 8)
N["penn_minus_us_documented"].update(zip(("diff_t", "p_t", "df_t"), diff_test_t(P["penn3"], P["us_documented"])))
N["us_documented_minus_europe"] = dict(zip(("diff", "p"), diff_test(P["us_documented"], P["europe"])))
# GSE141910 and GSE57338 share hearts, so the three-dataset Penn pool is not three independent estimates;
# sensitivity: the Penn pool without GSE57338
PENN2 = [c for c in PENN if c != "GSE57338"]
P2 = pool(PENN2)
N["penn_no_overlap"] = dict(cohorts=",".join(PENN2), d=P2["d"], se=P2["se"],
                            **{f"{k}_{s}": v for k, other in (("other19", P["other19"]), ("us_doc", P["us_documented"]))
                               for s, v in zip(("diff", "p"), diff_test(P2, other))})
o = P["other19"]
N["penn_inside_other19_PI"] = bool(o["pi_lo"] <= P["penn3"]["d"] <= o["pi_hi"])
N["penn_datasets_inside_other19_PI"] = int(sum(o["pi_lo"] <= Di.loc[c, "d_qc"] <= o["pi_hi"] for c in PENN))
x = Di.loc[OTHER]
sig = x.p_qc < 0.05
N["other19_sig_pos"] = int((sig & (x.d_qc > 0)).sum())
N["other19_sig_neg"] = int((sig & (x.d_qc < 0)).sum())
N["other19_sig_pos_cohorts"] = ",".join(sorted(x.index[sig & (x.d_qc > 0)]))
N["other19_sig_neg_cohorts"] = ",".join(sorted(x.index[sig & (x.d_qc < 0)]))
print("pools:\n", pd.DataFrame(prow)[["pool", "k", "d", "lo", "hi", "p", "I2", "tau"]].round(3).to_string(), flush=True)

# ---------------------------------------------------------------- 2. meta-regression
MODS = {"region_us": ["us"], "region_3level": ["europe", "asia"], "control_donor": ["control_donor"],
        "lvad_core": ["lvad_core"], "isch_frac": ["isch_frac"], "rnaseq": ["rnaseq"], "year": ["year5"]}
PRIM = D[(D.role == "other") | (D.cohort == "GSE141910")].reset_index(drop=True)


def design(sub, cols, add_penn=False):
    ok = sub[cols].notna().all(axis=1).to_numpy().copy()
    if any(c in ("us", "europe", "asia") for c in cols):
        ok = ok & (sub.region != "unknown").to_numpy()
    s = sub[ok]
    X = np.column_stack([np.ones(len(s))] + [s[c].to_numpy(float) for c in cols] +
                        ([s.penn.to_numpy(float)] if add_penn else []))
    return s, X


def perm_p(y, v, X, nperm):
    obs = metareg(y, v, X, [f"c{i}" for i in range(X.shape[1])])["F"]
    cnt = 0
    for _ in range(nperm):
        Xp = X.copy()
        Xp[:, 1:] = X[rng.permutation(len(y))][:, 1:]
        cnt += metareg(y, v, Xp, [f"c{i}" for i in range(X.shape[1])])["F"] >= obs - 1e-12
    return (cnt + 1) / (nperm + 1)


rows = []
for setname, sub in (("primary", PRIM), ("other_only", D[D.role == "other"].reset_index(drop=True))):
    for mname, cols in MODS.items():
        s, X = design(sub, cols)
        fit = r2_vs_null(s.d_qc.to_numpy(float), s.v.to_numpy(float), X, ["intercept"] + cols)
        pp = (perm_p(s.d_qc.to_numpy(float), s.v.to_numpy(float), X, 5000)
              if (setname == "primary" and mname == "region_us") else np.nan)
        rows.append(dict(set=setname, moderator=mname, k=fit["k"], tau2_null=fit["tau2_null"], I2_null=fit["I2_null"],
                         tau2=fit["tau2"], R2=fit["R2"], I2_res=fit["I2_res"], KH_F=fit["F"], KH_p=fit["F_p"], perm_p=pp,
                         **{f"b_{c}": fit["coef"][c]["b"] for c in cols}, **{f"se_{c}": fit["coef"][c]["se"] for c in cols},
                         **{f"p_{c}": fit["coef"][c]["p"] for c in cols}))
# Penn indicator added to the region model
s, X = design(PRIM, ["us"], add_penn=True)
fit = metareg(s.d_qc, s.v, X, ["intercept", "us", "penn"])
rows.append(dict(set="primary", moderator="region_us+penn", k=fit["k"], tau2=fit["tau2"], I2_res=fit["I2_res"],
                 b_us=fit["coef"]["us"]["b"], p_us=fit["coef"]["us"]["p"], b_penn=fit["coef"]["penn"]["b"],
                 se_penn=fit["coef"]["penn"]["se"], p_penn=fit["coef"]["penn"]["p"]))
# without the cohorts of uncertain site
s, X = design(PRIM[PRIM.site_documented == 1].reset_index(drop=True), ["us"])
fit = r2_vs_null(s.d_qc.to_numpy(float), s.v.to_numpy(float), X, ["intercept", "us"])
rows.append(dict(set="primary_documented_sites", moderator="region_us", k=fit["k"], tau2_null=fit["tau2_null"],
                 tau2=fit["tau2"], R2=fit["R2"], I2_res=fit["I2_res"], KH_p=fit["F_p"], b_us=fit["coef"]["us"]["b"],
                 p_us=fit["coef"]["us"]["p"]))
# leave one cohort out
s0, _ = design(PRIM, ["us"])
loo = []
for c in s0.cohort:
    s, X = design(s0[s0.cohort != c].reset_index(drop=True), ["us"])
    fit = r2_vs_null(s.d_qc.to_numpy(float), s.v.to_numpy(float), X, ["intercept", "us"])
    loo.append(dict(left_out=c, b_us=fit["coef"]["us"]["b"], p_us=fit["coef"]["us"]["p"], R2=fit["R2"]))
LOO = pd.DataFrame(loo)
save_tsv(LOO, RES / "region_leave_one_out.tsv")
# centers that supplied more than one cohort (Valencia, Bad Oeynhausen, Washington University): leave each center
# out whole, and permute the region labels between centers in place of cohorts (own seed, so that the draws of
# the cohort-level permutation and the later steps are unchanged)
multi = s0.groupby("site").cohort.agg(list)
multi = multi[multi.map(len) > 1]
loco = []
for site, cs in multi.items():
    s, X = design(s0[~s0.cohort.isin(cs)].reset_index(drop=True), ["us"])
    fit = r2_vs_null(s.d_qc.to_numpy(float), s.v.to_numpy(float), X, ["intercept", "us"])
    loco.append(dict(left_out=site, cohorts=",".join(cs), k=fit["k"], b_us=fit["coef"]["us"]["b"],
                     p_us=fit["coef"]["us"]["p"], R2=fit["R2"]))
LOCO = pd.DataFrame(loco)
save_tsv(LOCO, RES / "region_leave_centre_out.tsv")
assert (s0.groupby("site").us.nunique() == 1).all()
_, Xc = design(s0, ["us"])
yc, vc = s0.d_qc.to_numpy(float), s0.v.to_numpy(float)
cen = s0.site.to_numpy()
units = pd.unique(cen)
lab = np.array([s0.us[cen == u].iloc[0] for u in units])
obs_c = metareg(yc, vc, Xc, ["intercept", "us"])["F"]
rng_c = np.random.default_rng(SEED + 1)
cnt = 0
for _ in range(5000):
    m_ = dict(zip(units, rng_c.permutation(lab)))
    Xp = Xc.copy()
    Xp[:, 1] = [m_[u] for u in cen]
    cnt += metareg(yc, vc, Xp, ["intercept", "us"])["F"] >= obs_c - 1e-12
N["loco_region"] = dict(n_centres=len(units), n_multi=len(multi), perm_p_centre=(cnt + 1) / 5001,
                        **{r.left_out.split(",")[0].replace(" ", "_"): dict(k=r.k, b_us=r.b_us, p_us=r.p_us, R2=r.R2)
                           for r in LOCO.itertuples()})
print("leave one center out:\n", LOCO.round(4).to_string(), "\ncenter-level permutation p", N["loco_region"]["perm_p_centre"],
      flush=True)
T = pd.DataFrame(rows)
save_tsv(T, RES / "metareg.tsv")
print("meta-regression:\n", T[["set", "moderator", "k", "tau2_null", "R2", "I2_res", "KH_p", "perm_p", "b_us", "p_us",
                               "b_europe", "p_europe", "b_asia", "p_asia", "b_penn", "p_penn"]].round(4).to_string(), flush=True)
N["loo_region"] = dict(b_min=LOO.b_us.min(), b_max=LOO.b_us.max(), p_max=LOO.p_us.max(), R2_min=LOO.R2.min(),
                       R2_max=LOO.R2.max(), n_p_below_005=int((LOO.p_us < 0.05).sum()), k=len(LOO))

# negative control: random 12-gene sets through the same region model
RS = pd.read_csv(RES / "random_sets_d.tsv.gz", sep="\t")
s0, X0 = design(PRIM, ["us"])
isg_fit = r2_vs_null(s0.d_qc.to_numpy(float), s0.v.to_numpy(float), X0, ["intercept", "us"])
rr = []
for _, r in RS.iterrows():
    y = r[s0.cohort].to_numpy(float)
    v = var_d(y, s0.n_hf, s0.n_nf)
    f = r2_vs_null(y, v, X0, ["intercept", "us"])
    rr.append(dict(set=int(r["set"]), b_us=f["coef"]["us"]["b"], p_us=f["coef"]["us"]["p"], R2=f["R2"],
                   tau2_null=f["tau2_null"]))
RR = pd.DataFrame(rr)
save_tsv(RR, RES / "random_sets_region.tsv")
N["random_sets"] = dict(n=len(RR), isg_b=isg_fit["coef"]["us"]["b"],
                        frac_b_ge_isg=float((RR.b_us >= isg_fit["coef"]["us"]["b"]).mean()),
                        n_b_ge_isg=int((RR.b_us >= isg_fit["coef"]["us"]["b"]).sum()),
                        frac_p_lt_005=float((RR.p_us < 0.05).mean()),
                        frac_explains=float(((RR.p_us < 0.05) & (RR.R2 >= 30)).mean()),
                        b_median=float(RR.b_us.median()), b_q95=float(RR.b_us.quantile(0.95)),
                        tau2_null_median=float(RR.tau2_null.median()), isg_tau2_null=isg_fit["tau2_null"],
                        isg_R2=isg_fit["R2"])
# random sets vary less between cohorts than the ISGs; compare on scales that allow for that
hiv = RR[RR.tau2_null >= isg_fit["tau2_null"]]
N["random_sets"].update(n_tau2_ge_isg=len(hiv), n_tau2_ge_isg_b_ge_isg=int((hiv.b_us >= isg_fit["coef"]["us"]["b"]).sum()),
                        n_R2_ge_isg_us_up=int(((RR.R2 >= isg_fit["R2"]) & (RR.b_us > 0)).sum()))
print("random sets:", N["random_sets"], flush=True)

# ---------------------------------------------------------------- 3. control arms on the rank scale
R = pd.read_csv(RES / "samples_rank.tsv.gz", sep="\t")
A = (R.groupby(["family", "cohort", "role", "grp"])
      .agg(n=("isg_rank", "size"), mean=("isg_rank", "mean"), sd=("isg_rank", "std"), gc=("gc_rank", "mean"),
           gc_sd=("gc_rank", "std"))
      .reset_index())
A["se"] = A["sd"] / np.sqrt(A["n"])
sfam = {f: float(np.sqrt(np.sum((a.n - 1) * a.sd ** 2) / np.sum(a.n - 1))) for f, a in A.groupby("family")}
sfam_gc = {f: float(np.sqrt(np.sum((a.n - 1) * a.gc_sd ** 2) / np.sum(a.n - 1))) for f, a in A.groupby("family")}


def dl_means(m, se):
    m, v = np.asarray(m, float), np.asarray(se, float) ** 2
    w = 1 / v
    fe = np.sum(w * m) / np.sum(w)
    Q = np.sum(w * (m - fe) ** 2)
    k = len(m)
    t2 = max(0.0, (Q - (k - 1)) / (np.sum(w) - np.sum(w ** 2) / np.sum(w))) if k > 1 else 0.0
    wr = 1 / (v + t2)
    return float(np.sum(wr * m) / np.sum(wr)), float(t2), float(1 / np.sum(wr))


# Penn decomposition: offsets of the Penn control and failing arms from the other cohorts' random-effects means
dec = []
for fam, pn in (("F1", "GSE5406"), ("F2", "GSE57338"), ("F3c", "GSE141910")):
    a = A[A.family == fam]
    oth = a[a.role == "other"]
    nf, hf = oth[oth.grp == "NF"], oth[oth.grp == "HF"]
    reNF, t2NF, vNF = dl_means(nf["mean"], nf["se"])
    reHF, t2HF, vHF = dl_means(hf["mean"], hf["se"])
    p = a[a.cohort == pn].set_index("grp")
    dNF = (p.loc["NF", "mean"] - reNF) / sfam[fam]
    dHF = (p.loc["HF", "mean"] - reHF) / sfam[fam]
    G = dHF - dNF
    dec.append(dict(family=fam, penn=pn, k_other=len(nf), s_f=sfam[fam], dNF_sd=dNF, dHF_sd=dHF, gap=G,
                    control_share=(-dNF / G) if G > 0 else np.nan,
                    z_NF=(p.loc["NF", "mean"] - reNF) / np.sqrt(t2NF + vNF + p.loc["NF", "se"] ** 2),
                    z_HF=(p.loc["HF", "mean"] - reHF) / np.sqrt(t2HF + vHF + p.loc["HF", "se"] ** 2),
                    NF_rank_from_bottom=int((nf["mean"] < p.loc["NF", "mean"]).sum()) + 1,
                    HF_rank_from_top=int((hf["mean"] > p.loc["HF", "mean"]).sum()) + 1, n_cohorts=len(nf) + 1))
DEC = pd.DataFrame(dec)
save_tsv(DEC, RES / "penn_decomposition.tsv")
print("Penn decomposition:\n", DEC.round(3).to_string(), flush=True)

# cohort d vs family-centered arm levels
rowsB = []
for fam in ("F1", "F2", "F3c"):
    a = A[A.family == fam]
    mu = a["mean"].mean()
    mu_gc = a[a.grp == "NF"].gc.mean()
    for c, g in a.groupby("cohort"):
        g = g.set_index("grp")
        sp = np.sqrt(((g.loc["HF", "n"] - 1) * g.loc["HF", "sd"] ** 2 + (g.loc["NF", "n"] - 1) * g.loc["NF", "sd"] ** 2)
                     / (g.loc["HF", "n"] + g.loc["NF", "n"] - 2))
        rowsB.append(dict(family=fam, cohort=c, role=g.role.iloc[0], region=Di.loc[c, "region"], d_qc=Di.loc[c, "d_qc"],
                          NFstar=(g.loc["NF", "mean"] - mu) / sfam[fam], HFstar=(g.loc["HF", "mean"] - mu) / sfam[fam],
                          gcNFstar=(g.loc["NF", "gc"] - mu_gc) / sfam_gc[fam],
                          rank_d=(g.loc["HF", "mean"] - g.loc["NF", "mean"]) / sp,
                          n_NF=int(g.loc["NF", "n"]), n_HF=int(g.loc["HF", "n"])))
B = pd.DataFrame(rowsB)
save_tsv(B, RES / "control_arms.tsv")
rNF, rHF = stats.spearmanr(B.d_qc, B.NFstar), stats.spearmanr(B.d_qc, B.HFstar)
Bo = B[B.role == "other"]
N["arms"] = dict(k=len(B), rho_NF=rNF[0], p_NF=rNF[1], rho_HF=rHF[0], p_HF=rHF[1],
                 rho_NF_other=stats.spearmanr(Bo.d_qc, Bo.NFstar)[0], rho_HF_other=stats.spearmanr(Bo.d_qc, Bo.HFstar)[0],
                 validity_rho=stats.spearmanr(B.rank_d, B.d_qc)[0],
                 gc_rho=stats.spearmanr(B.gcNFstar, B.NFstar)[0], gc_p=stats.spearmanr(B.gcNFstar, B.NFstar)[1],
                 sd_NF=float(B.NFstar.std(ddof=1)), sd_HF=float(B.HFstar.std(ddof=1)),
                 decomp=DEC.set_index("family")[["dNF_sd", "dHF_sd", "control_share", "z_NF", "z_HF"]].to_dict("index"))
for reg in ("US", "Europe"):
    b = B[(B.region == reg) & (B.role == "other")]
    N["arms"][f"mean_NFstar_{reg}_other"] = float(b.NFstar.mean())
    N["arms"][f"mean_HFstar_{reg}_other"] = float(b.HFstar.mean())
    N["arms"][f"k_{reg}_other"] = len(b)
print("arms:", {k: v for k, v in N["arms"].items() if k != "decomp"}, flush=True)

# split-sample check: arm level from one half of the arm, d from the other half
groups = {k: g for k, g in R.groupby(["family", "cohort"])}
fam_mu = A.groupby("family")["mean"].mean()


def pooled_d(h, n):
    sp = np.sqrt(((len(h) - 1) * h.var(ddof=1) + (len(n) - 1) * n.var(ddof=1)) / (len(h) + len(n) - 2))
    return (h.mean() - n.mean()) / sp


split = {"NF": [], "HF": []}
for _ in range(1000):
    for arm in ("NF", "HF"):
        lv, dd = [], []
        for (fam, c), g in groups.items():
            a = g[g.grp == arm].isg_rank.to_numpy()
            o_ = g[g.grp != arm].isg_rank.to_numpy()
            p = rng.permutation(len(a))
            h1, h2 = a[p[: len(a) // 2]], a[p[len(a) // 2:]]
            if len(h2) < 2 or len(h1) < 1:
                continue
            lv.append((h1.mean() - fam_mu[fam]) / sfam[fam])
            dd.append(pooled_d(o_, h2) if arm == "NF" else pooled_d(h2, o_))
        split[arm].append(stats.spearmanr(dd, lv)[0])
sims = []
for arm in ("NF", "HF"):
    v = np.array(split[arm])
    sims.append(dict(analysis="split_sample", arm=arm, mean=v.mean(), lo=np.percentile(v, 2.5), hi=np.percentile(v, 97.5)))
# symmetric-variance null: both arms vary equally between cohorts; observed arm sizes
obs_asym = -rNF[0] - rHF[0]
nNF = np.array([(g.grp == "NF").sum() for g in groups.values()])
nHF = np.array([(g.grp == "HF").sum() for g in groups.values()])
for tau in (0.25, 0.5, 1.0):
    asym = []
    for _ in range(2000):
        off = rng.normal(0, 0.5, len(nNF))
        mNF = off + rng.normal(0, tau, len(nNF)) + rng.normal(0, 1, len(nNF)) / np.sqrt(nNF)
        mHF = off + 0.5 + rng.normal(0, tau, len(nNF)) + rng.normal(0, 1, len(nNF)) / np.sqrt(nHF)
        d = mHF - mNF
        asym.append(-stats.spearmanr(d, mNF)[0] - stats.spearmanr(d, mHF)[0])
    asym = np.array(asym)
    sims.append(dict(analysis=f"symmetric_null_tau{tau}", arm="NF-HF", mean=asym.mean(), lo=np.percentile(asym, 2.5),
                     hi=np.percentile(asym, 97.5), p=float((np.sum(asym >= obs_asym) + 1) / (len(asym) + 1))))
SIM = pd.DataFrame(sims)
save_tsv(SIM, RES / "control_arm_checks.tsv")
N["arms"]["split_NF"] = SIM.iloc[0][["mean", "lo", "hi"]].to_dict()
N["arms"]["split_HF"] = SIM.iloc[1][["mean", "lo", "hi"]].to_dict()
N["arms"]["obs_asym"] = obs_asym
N["arms"]["sym_null_p"] = {r.analysis.split("tau")[1]: r.p for r in SIM.itertuples() if r.analysis.startswith("symm")}
print(SIM.round(3).to_string(), flush=True)

# ---------------------------------------------------------------- 4. composition
m1, m2 = pool(PENN, "d_qc"), pool(PENN, "d_m2")
o1, o2 = pool(OTHER, "d_qc"), pool(OTHER, "d_m2")
g1, g2 = diff_test(m1, o1), diff_test(m2, o2)
N["composition"] = dict(penn_M1=m1["d"], penn_M2=m2["d"], penn_atten_pct=100 * (1 - m2["d"] / m1["d"]),
                        per_dataset={c: dict(M1=Di.loc[c, "d_qc"], M2=Di.loc[c, "d_m2"],
                                             atten_pct=100 * (1 - Di.loc[c, "d_m2"] / Di.loc[c, "d_qc"])) for c in PENN},
                        other_M1=o1["d"], other_M2=o2["d"], gap_M1=g1[0], gap_M2=g2[0], gap_p_M2=g2[1],
                        gap_shrink_pct=100 * (1 - g2[0] / g1[0]),
                        n_imm_lower_hf=int((D.d_imm < 0).sum()), n_cohorts=len(D),
                        gap_p_M2_no_overlap=diff_test(pool(PENN2, "d_m2"), o2)[1])
# the region model on the adjusted effects (same cohorts and design as the primary region model)
s, X = design(PRIM, ["us"])
fit = r2_vs_null(s.d_m2.to_numpy(float), var_d(s.d_m2, s.n_hf, s.n_nf), X, ["intercept", "us"])
N["composition"].update(region_b_M2=fit["coef"]["us"]["b"], region_p_M2=fit["coef"]["us"]["p"], region_R2_M2=fit["R2"],
                        us_doc_M2=pool(us_doc, "d_m2")["d"], europe_M2=pool(eu, "d_m2")["d"])
comp = D[["cohort", "role", "region", "n_hf", "n_nf", "d_qc", "d_m2", "d_imm", "d_endo"]].copy()
save_tsv(comp, RES / "composition.tsv")
print("composition:", N["composition"], flush=True)

# ---------------------------------------------------------------- 5. positive controls
# pass: NPPA or NPPB higher in failing hearts, and MYH6 lower (where MYH6 is measured)
pcok = ((D.d_NPPA > 0) | (D.d_NPPB > 0)) & (D.d_MYH6.isna() | (D.d_MYH6 < 0))
N["positive_controls"] = dict(n_pass=int(pcok.sum()), n=len(D), n_nppa_up=int((D.d_NPPA > 0).sum()),
                              n_myh6_measured=int(D.d_MYH6.notna().sum()),
                              n_nppb_up=int((D.d_NPPB > 0).sum()), n_nppb_measured=int(D.d_NPPB.notna().sum()),
                              n_myh6_down=int((D.d_MYH6 < 0).sum()),
                              europe_pass=int(pcok[D.region == "Europe"].sum()), europe_n=int((D.region == "Europe").sum()),
                              failing=",".join(D.cohort[~pcok]))
print("positive controls:", N["positive_controls"], flush=True)

# ---------------------------------------------------------------- per-cohort table for the figures
out = D[["cohort", "role", "region", "site", "site_documented", "family", "unit", "n_hf", "n_nf", "d_raw", "d_qc", "p_qc",
         "v", "d_m2", "d_NPPA", "d_NPPB", "d_MYH6"]].copy()
out["lo"] = out.d_qc - 1.96 * np.sqrt(out.v)
out["hi"] = out.d_qc + 1.96 * np.sqrt(out.v)
save_tsv(out, RES / "cohort_table.tsv")
write_json(N, RES / "meta_summary.json")
print("done", flush=True)

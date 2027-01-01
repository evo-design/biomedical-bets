#!/usr/bin/env python3
"""Step 02: every test on the module scores of step 01.

Reads results/scores/<stratum>.tsv and results/random_modules.tsv. Writes
  results/cohort_summary.tsv     per stratum: NK-low counts, Fisher tests, Hedges g, module medians, adjusted model
  results/decomposition.tsv      per stratum: IPF coefficient unadjusted, with one covariate (capillary, T cell,
                                 fibroblast/matrix, alveolar type 1) and with the fixed covariates; shares removed;
                                 NK-low lungs left after capillary-only adjustment; within-IPF correlations
  results/controls.tsv           random-module and planted-signal controls per stratum
  results/n02.json               every number used downstream
All computations are on units (lungs, or donor means where donors gave several samples).
"""
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, norm, spearmanr
from statsmodels.regression.linear_model import OLS
from statsmodels.stats.contingency_tables import StratifiedTable
from statsmodels.tools.tools import add_constant

from common import *

MODS = list(MODULES)
MIMICS = {"GSE47460-GPL14550": ["HP", "NSIP", "COPD"], "GSE47460-GPL6480": ["HP", "NSIP", "COPD"],
          "GSE32537": ["NSIP", "RBILD"], "GSE150910-full": ["CHP"], "GSE150910-LTRC": ["CHP"],
          "GSE150910-nonLTRC": ["CHP"], "GSE150910-UCSF": ["CHP"], "GSE134692": ["ALI"], "GSE10667": ["IPF_AE"],
          "GSE110147": ["NSIP", "MIXED"], "GSE213001": ["ILD"]}
TCELL_MATERIAL = -0.5     # "materially lower": median IPF minus control below -0.5 control SD
N_PLANT = 200
fh = open(RES / "02_tests_log.txt", "w")


def load(name):
    S = pd.read_csv(RES / "scores" / f"{name}.tsv", sep="\t", index_col=0, dtype={"unit": str})
    S.index = S.index.astype(object)
    mods = [m for m in MODS if m in S.columns]
    U = S.groupby("unit")[mods].mean()
    ul = S.groupby("unit")["label"].first()
    hc_loo = S.loc[S.label == "HC"].groupby("unit")["NK_LOO"].mean()
    return S, U, ul, hc_loo, mods


def ols(y, X):
    return OLS(np.asarray(y, float), add_constant(np.asarray(X, float), has_constant="add")).fit()


def ipf_coef(D, covs):
    f = ols(D["NK_CYTO"], D[["IPF"] + covs])
    ci = f.conf_int()[1]
    return {"coef": float(f.params[1]), "se": float(f.bse[1]), "p": float(f.pvalues[1]), "ci": [float(ci[0]), float(ci[1])]}


def resid_low(D, covs):
    """NK-low IPF units still below -2 after regressing NK on covs (no IPF term); residuals scaled to controls,
    centred on the control mean ('centred') or not ('literal')."""
    f = ols(D["NK_CYTO"], D[covs])
    r = pd.Series(f.resid, index=D.index)
    rh = r[D.IPF == 0]
    cen = (r - rh.mean()) / rh.std(ddof=1)
    lit = r / rh.std(ddof=1)
    low = D.index[(D.IPF == 1) & (D.NK_CYTO < NK_LOW)]
    return int((cen.loc[low] < NK_LOW).sum()), int((lit.loc[low] < NK_LOW).sum()), len(low)


def resid_low_within(D, covs):
    """As resid_low (centred), but with the covariate slopes fitted alongside an IPF term, so that they reflect
    variation within groups; the IPF effect stays in the residual."""
    f = ols(D["NK_CYTO"], D[["IPF"] + covs])
    r = pd.Series(f.resid, index=D.index) + f.params[1] * D.IPF
    rh = r[D.IPF == 0]
    cen = (r - rh.mean()) / rh.std(ddof=1)
    low = D.index[(D.IPF == 1) & (D.NK_CYTO < NK_LOW)]
    return int((cen.loc[low] < NK_LOW).sum())


def rho_ci(x, y):
    rho, p = spearmanr(x, y)
    n = len(x)
    se = np.sqrt(1.06 / (n - 3))
    z = np.arctanh(rho)
    return float(rho), float(p), [float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se))]


names = sorted(p.stem for p in (RES / "scores").glob("*.tsv"))
N = {"strata": {}, "params": {"nk_low": NK_LOW, "tcell_material": TCELL_MATERIAL, "n_random": N_RANDOM,
                              "n_plant": N_PLANT, "seed": SEED, "sd_floor": SD_FLOOR, "min_frac": MIN_FRAC}}
summ, dec = [], []
for name in names:
    S, U, ul, hc_loo, mods = load(name)
    r = {"n_units": {k: int(v) for k, v in ul.value_counts().sort_index().items()}}
    hc_u = ul.index[ul == "HC"]
    ipf_u = ul.index[ul == "IPF"]
    counts = {}
    for g in ["IPF"] + MIMICS.get(name, []):
        idx = ul.index[ul == g]
        if len(idx):
            counts[g] = [int((U.loc[idx, "NK_CYTO"] < NK_LOW).sum()), len(idx)]
    counts["HC_in"] = [int((U.loc[hc_u, "NK_CYTO"] < NK_LOW).sum()), len(hc_u)]
    counts["HC_LOO"] = [int((hc_loo.loc[hc_u] < NK_LOW).sum()), len(hc_u)]
    r["counts"] = counts
    a, n1 = counts["IPF"]
    b, n2 = counts["HC_LOO"]
    r["p_ipf_vs_hc"] = fisher_greater(a, n1, b, n2)
    for g in MIMICS.get(name, []):
        if g in counts:
            r[f"p_ipf_vs_{g}"] = fisher_greater(a, n1, counts[g][0], counts[g][1])
    xi, xh = U.loc[ipf_u, "NK_CYTO"], U.loc[hc_u, "NK_CYTO"]
    r["hedges_g"], r["hedges_v"] = hedges_g(xi, xh)
    r["mwu_p_less"] = float(mannwhitneyu(xi, xh, alternative="less").pvalue)
    r["median"] = {m: [float(U.loc[ipf_u, m].median()), float(U.loc[hc_u, m].median())] for m in mods}
    r["median_diff"] = {m: r["median"][m][0] - r["median"][m][1] for m in mods}
    if "location" in S.columns:  # GSE213001 apex and base samples of IPF lungs
        r["location"] = {}
        for loc in ["Apex", "Base"]:
            ii = S.index[(S.label == "IPF") & (S.location == loc)]
            r["location"][loc] = {"nk_low": int((S.loc[ii, "NK_CYTO"] < NK_LOW).sum()), "n": len(ii),
                                  "n_donors": int(S.loc[ii, "unit"].nunique()),
                                  "median_nk": float(S.loc[ii, "NK_CYTO"].median()),
                                  "median_cap": float(S.loc[ii, "CAP"].median())}
        ii = S.index[S.label == "IPF"]
        r["sample_level"] = {"IPF": [int((S.loc[ii, "NK_CYTO"] < NK_LOW).sum()), len(ii)],
                             "HC_LOO": [int((S.loc[S.label == "HC", "NK_LOO"] < NK_LOW).sum()), int((S.label == "HC").sum())]}
    if "stype" in S.columns and name == "GSE150910-full":
        r["sample_type"] = {}
        for st in ["explant", "biopsy"]:
            ii = S.index[(S.label == "IPF") & (S.stype == st)]
            r["sample_type"][st] = [int((S.loc[ii, "NK_CYTO"] < NK_LOW).sum()), len(ii)]
    # models on IPF and control units
    keep = ul.index[ul.isin(["IPF", "HC"])]
    D = U.loc[keep].copy()
    D["IPF"] = (ul.loc[keep] == "IPF").astype(float)
    covs = [c for c in COVS if c in D.columns]
    r["covariates"] = covs
    r["adjusted"] = ipf_coef(D, covs)
    rc, rl, nl = resid_low(D, covs)
    r["resid_full"] = {"centred": rc, "literal": rl, "n_nklow": nl}
    d = {"stratum": name, "n_IPF": int(D.IPF.sum()), "n_HC": int((1 - D.IPF).sum())}
    fits = {"unadj": [], "CAP": ["CAP"], "TCELL": ["TCELL"], "FIB": ["FIB"], "AT1": ["AT1"], "full": covs}
    for tag, cv in fits.items():
        if all(c in D.columns for c in cv):
            f = ipf_coef(D, cv)
            d[f"coef_{tag}"], d[f"se_{tag}"], d[f"p_{tag}"] = f["coef"], f["se"], f["p"]
    for tag in ["CAP", "TCELL", "FIB", "AT1", "full"]:
        if f"coef_{tag}" in d:
            d[f"share_{tag}"] = 1 - d[f"coef_{tag}"] / d["coef_unadj"]
    rc, rl, nl = resid_low(D, ["CAP"])
    d["nklow_IPF"], d["remain_after_CAP"], d["remain_after_CAP_literal"] = nl, rc, rl
    d["remain_after_CAP_within"] = resid_low_within(D, ["CAP"])
    if name == "GSE134692":  # two sequencing batches with different IPF shares (batch 2 holds all ALI samples)
        bt = S.groupby("unit")["batch"].first().loc[keep]
        Db = D.assign(batch2=(bt == sorted(bt.unique())[1]).astype(float).values)
        r["batch"] = {"n": {str(k): {g: int(((bt == k) & (ul.loc[keep] == g)).sum()) for g in ["IPF", "HC"]}
                            for k in sorted(bt.unique())},
                      "coef_unadj": ipf_coef(Db, ["batch2"])["coef"], "coef_CAP": ipf_coef(Db, ["CAP", "batch2"])["coef"]}
    ip = D.index[D.IPF == 1]
    for m in ["CAP", "TCELL", "FIB", "AT1"]:
        if m in D.columns:
            rho, p, ci = rho_ci(D.loc[ip, "NK_CYTO"], D.loc[ip, m])
            d[f"rho_NK_{m}"], d[f"p_rho_{m}"], d[f"rho_lo_{m}"], d[f"rho_hi_{m}"] = rho, p, ci[0], ci[1]
    d["median_TCELL_IPF_minus_HC"] = r["median_diff"].get("TCELL", np.nan)
    d["median_CAP_IPF"] = r["median"]["CAP"][0]
    dec.append(d)
    r["decomposition"] = d
    N["strata"][name] = r
    log(fh, f"{name}: NK-low " + ", ".join(f"{k} {v[0]}/{v[1]}" for k, v in counts.items())
        + f"; p {r['p_ipf_vs_hc']:.3g}; g {r['hedges_g']:.3f}; adjusted {r['adjusted']['coef']:.3f} "
          f"(p {r['adjusted']['p']:.3g}); residual {r['resid_full']['centred']}/{r['resid_full']['n_nklow']}; unadj {d['coef_unadj']:.3f}, CAP {d['coef_CAP']:.3f} "
          f"(share {d['share_CAP']:.2f}); remain {d['remain_after_CAP']}/{d['nklow_IPF']}")

# ---------------------------------------------------------------- site tests
N["site"] = {}
s150 = load("GSE150910-full")
S, U, ul, hc_loo, mods = s150
nonl = S.index[S.inst != "LTRC"]
N["site"]["nonLTRC_pooled_ref"] = {g: [int((S.loc[nonl][S.loc[nonl].label == g].NK_CYTO < NK_LOW).sum()),
                                       int((S.loc[nonl].label == g).sum())] for g in ["IPF", "CHP"]}
N["site"]["hc_mean_by_inst"] = {i: float(S.loc[(S.inst == i) & (S.label == "HC"), "NK_CYTO"].mean())
                                for i in ["LTRC", "PT", "UCSF"]}
N["site"]["hc_n_by_inst"] = {i: int(((S.inst == i) & (S.label == "HC")).sum()) for i in ["LTRC", "PT", "UCSF"]}
k = S.index[S.label.isin(["IPF", "HC"])]
D = pd.DataFrame({"NK": S.loc[k, "NK_CYTO"], "IPF": (S.loc[k, "label"] == "IPF").astype(float),
                  "non": (S.loc[k, "inst"] != "LTRC").astype(float)})
D["x"] = D.IPF * D.non
f = ols(D.NK, D[["IPF", "non", "x"]])
N["site"]["interaction"] = {"coef": float(f.params[3]), "p": float(f.pvalues[3])}
# inside the non-LTRC part of GSE150910, IPF and control lungs come from different sites (NJH and VU gave IPF lungs
# only), so refit its IPF coefficient with site indicators, without and with the capillary score
Sn = load("GSE150910-nonLTRC")[0]
if not Sn.unit.is_unique:
    raise SystemExit("GSE150910-nonLTRC: expected one sample per lung")
Dn = Sn.loc[Sn.label.isin(["IPF", "HC"])].copy()
Dn["IPF"] = (Dn.label == "IPF").astype(float)
ic = []
for i in sorted(set(Dn.inst) - {"PT"}):
    Dn["i_" + i] = (Dn.inst == i).astype(float)
    ic.append("i_" + i)
cu, cc = ipf_coef(Dn, ic), ipf_coef(Dn, ["CAP"] + ic)
N["site"]["nonLTRC_site_adjusted"] = {
    "n": {i: {g: int(((Dn.inst == i) & (Dn.label == g)).sum()) for g in ["IPF", "HC"]} for i in sorted(set(Dn.inst))},
    "coef_unadj": cu, "coef_CAP": cc, "share_CAP": 1 - cc["coef"] / cu["coef"]}

tabs, n_ind = [], 0
for s in NONLTRC_STRATA:
    c = N["strata"][s]["counts"]
    tabs.append(np.array([[c["IPF"][0], c["IPF"][1] - c["IPF"][0]], [c["HC_LOO"][0], c["HC_LOO"][1] - c["HC_LOO"][0]]], float))
    n_ind += N["strata"][s]["p_ipf_vs_hc"] < 0.05
st = StratifiedTable(tabs)
orp = float(st.oddsratio_pooled)
tn = st.test_null_odds(correction=False)
p1 = float(tn.pvalue / 2 if orp > 1 else 1 - tn.pvalue / 2)
N["site"]["cmh"] = {"or": orp, "p_one_sided": p1, "n_strata_p05": int(n_ind), "n_strata": len(NONLTRC_STRATA)}
N["site"]["verdict"] = ("not restricted" if (p1 < 0.05 and n_ind >= 2) else
                        ("restricted" if p1 >= 0.05 else "partly restricted"))
for grp, ks in [("LTRC", LTRC_STRATA), ("nonLTRC", NONLTRC_STRATA)]:
    tot = {key: [sum(N["strata"][s]["counts"][key][0] for s in ks), sum(N["strata"][s]["counts"][key][1] for s in ks)]
           for key in ["IPF", "HC_LOO"]}
    gs = [N["strata"][s]["hedges_g"] for s in ks]
    vs = [N["strata"][s]["hedges_v"] for s in ks]
    g, se, p, tau2, Q = dersimonian_laird(gs, vs)
    cs = np.array([N["strata"][s]["adjusted"]["coef"] for s in ks])
    ses = np.array([N["strata"][s]["adjusted"]["se"] for s in ks])
    w = 1 / ses ** 2
    cf, sef = float(np.sum(w * cs) / np.sum(w)), float(np.sqrt(1 / np.sum(w)))
    rc = sum(N["strata"][s]["resid_full"]["centred"] for s in ks)
    rn = sum(N["strata"][s]["resid_full"]["n_nklow"] for s in ks)
    N["site"][grp] = {"totals": tot, "share_ipf": tot["IPF"][0] / tot["IPF"][1], "share_hc": tot["HC_LOO"][0] / tot["HC_LOO"][1],
                      "pooled_g": g, "pooled_g_se": se, "pooled_g_ci": [g - 1.96 * se, g + 1.96 * se], "pooled_g_p": p,
                      "pooled_adj_coef": cf, "pooled_adj_se": sef, "pooled_adj_p": float(2 * norm.sf(abs(cf / sef))),
                      "resid_full_centred": [rc, rn]}
gl, gn = N["site"]["LTRC"], N["site"]["nonLTRC"]
zq = (gl["pooled_g"] - gn["pooled_g"]) / np.sqrt(gl["pooled_g_se"] ** 2 + gn["pooled_g_se"] ** 2)
N["site"]["g_difference_p"] = float(2 * norm.sf(abs(zq)))
log(fh, f"site: nonLTRC {gn['totals']}; LTRC {gl['totals']}; CMH OR {orp:.2f} p {p1:.3g}; {n_ind}/6; "
        f"g {gn['pooled_g']:.3f} vs {gl['pooled_g']:.3f} (p {N['site']['g_difference_p']:.3g}); "
        f"adj {gn['pooled_adj_coef']:.3f} (SE {gn['pooled_adj_se']:.3f}) vs {gl['pooled_adj_coef']:.3f}")

# ---------------------------------------------------------------- decomposition summaries
DEC = pd.DataFrame(dec).set_index("stratum")
D10 = DEC.loc[DECOMP_STRATA]
# shares are undefined where there is no shift to remove, so medians use the strata with an IPF shift
shifted = [s for s in DECOMP_STRATA if DEC.loc[s, "coef_unadj"] < -0.3]
sh = D10["share_CAP"]
in_band = sh[(sh >= 0.5) & (sh <= 1.0)]
N["decomp"] = {
    "share_CAP": sh.to_dict(),
    "n_strata": len(D10),
    "n_share_half_to_all": int(len(in_band)),
    "share_band_range": [float(in_band.min()), float(in_band.max())],
    "n_share_over_one": int((sh > 1).sum()),
    "nklow_total": int(D10["nklow_IPF"].sum()), "remain_total": int(D10["remain_after_CAP"].sum()),
    "remain_total_literal": int(D10["remain_after_CAP_literal"].sum()),
    "remain_total_within": int(D10["remain_after_CAP_within"].sum()),
    "rho_NK_CAP": D10["rho_NK_CAP"].to_dict(), "rho_NK_FIB": D10["rho_NK_FIB"].to_dict(),
    "rho_NK_AT1": D10["rho_NK_AT1"].to_dict(),
    "median_share": {t: float(D10.loc[shifted, f"share_{t}"].median()) for t in ["CAP", "TCELL", "FIB", "AT1", "full"]},
    "n_shifted": len(shifted),
}
P9 = DEC.loc[PRIMARY_COHORTS]
tdiff = P9["median_TCELL_IPF_minus_HC"]
N["tcell"] = {"n_cohorts": len(P9), "n_not_material": int((tdiff >= TCELL_MATERIAL).sum()),
              "range_not_material": [float(tdiff[tdiff >= TCELL_MATERIAL].min()), float(tdiff[tdiff >= TCELL_MATERIAL].max())],
              "material": {k: float(v) for k, v in tdiff[tdiff < TCELL_MATERIAL].items()},
              "cap_median_ipf": P9["median_CAP_IPF"].to_dict(),
              "n_cap_lower": int(sum(N["strata"][s]["median_diff"]["CAP"] < 0 for s in PRIMARY_COHORTS)),
              "cap_median_ipf_range": [float(P9["median_CAP_IPF"].max()), float(P9["median_CAP_IPF"].min())]}

# ---------------------------------------------------------------- controls
R = pd.read_csv(RES / "random_modules.tsv", sep="\t")
ctrl = []
rng = np.random.default_rng(SEED + 1)
for s in DECOMP_STRATA:
    Ss, U, ul, hc_loo, mods = load(s)
    keep = ul.index[ul.isin(["IPF", "HC"])]
    ipf = (ul.loc[keep] == "IPF").astype(float).values
    cap = U.loc[keep, "CAP"].values
    rr = R[R.stratum == s]["share_explained"]
    row = {"stratum": s, "share_CAP": float(DEC.loc[s, "share_CAP"]), "random_median": float(rr.median()),
           "random_q025": float(rr.quantile(0.025)), "random_q975": float(rr.quantile(0.975)),
           "random_frac_ge_CAP": float((rr >= DEC.loc[s, "share_CAP"]).mean())}
    # planted signals: an NK score that is (a) capillary-driven, or (b) an IPF deficit independent of capillaries
    shift = cap[ipf == 1].mean() - cap[ipf == 0].mean()
    beta = -1.4 / shift  # unadjusted IPF shift of about -1.4 control SD carried by the capillary score
    pa, pb = [], []
    for _ in range(N_PLANT):
        e = rng.standard_normal(len(ipf))
        ya = beta * cap + e
        yb = -1.4 * ipf + e
        for y, out in [(ya, pa), (yb, pb)]:
            b0 = ols(y, ipf[:, None]).params[1]
            b1 = ols(y, np.column_stack([ipf, cap])).params[1]
            out.append(1 - b1 / b0)
    row["planted_cap_median"], row["planted_ipf_median"] = float(np.median(pa)), float(np.median(pb))
    ctrl.append(row)
C = pd.DataFrame(ctrl).set_index("stratum")
C.to_csv(RES / "controls.tsv", sep="\t", float_format="%.6g")
N["controls"] = {"per_stratum": C.to_dict(orient="index"),
                 "random_median_range": [float(C.loc[shifted, "random_median"].min()), float(C.loc[shifted, "random_median"].max())],
                 "n_shifted": len(shifted),
                 "n_cap_above_random_q975": int((C.loc[shifted, "share_CAP"] > C.loc[shifted, "random_q975"]).sum()),
                 "planted_cap_range": [float(C["planted_cap_median"].min()), float(C["planted_cap_median"].max())],
                 "planted_ipf_range": [float(C["planted_ipf_median"].min()), float(C["planted_ipf_median"].max())]}
log(fh, C.to_string())

DEC.reset_index().to_csv(RES / "decomposition.tsv", sep="\t", index=False, float_format="%.6g")
rows = []
for s, r in N["strata"].items():
    c = r["counts"]
    rows.append({"stratum": s, **{f"nklow_{k}": f"{v[0]}/{v[1]}" for k, v in c.items()}, "p_ipf_vs_hc": r["p_ipf_vs_hc"],
                 "hedges_g": r["hedges_g"], "adj_coef": r["adjusted"]["coef"], "adj_se": r["adjusted"]["se"],
                 "adj_p": r["adjusted"]["p"], "resid_centred": f"{r['resid_full']['centred']}/{r['resid_full']['n_nklow']}",
                 **{f"median_{m}_IPF": v[0] for m, v in r["median"].items()},
                 **{f"median_{m}_HC": v[1] for m, v in r["median"].items()}})
pd.DataFrame(rows).sort_values("stratum").to_csv(RES / "cohort_summary.tsv", sep="\t", index=False, float_format="%.6g")
dump(N, RES / "n02.json")
log(fh, "DONE")

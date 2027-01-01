"""Step 5: numbers.json and the base-rate table from the aggregate results of steps 2 to 4.

Positive predictive value (PPV) of an exploratory re-standardised call = sens * p / (sens * p + f * (1 - p)), with sensitivity from the
GSE59216 carriers (both platforms) or from the independent T-cell cohort, counting only carrier calls that pass the
same global check as the false calls, and the false-call rate f from
non-inflamed non-carriers (healthy controls and people with schizophrenia, bipolar disorder or major depression) in
the blood series of the scan (primary) or in all 47 scanned matrices (a broader denominator). The interval is
the PPV at the two ends of the Wilson 95% interval of f; uncertainty in sensitivity is not included.

Writes numbers.json and results/ppv.tsv.
"""
import json

import numpy as np
import pandas as pd

from common import HERE, RES, NONINFLAMED, PSYCH, TISSUE, wilson, ppv

S = pd.read_csv(RES / "scan_by_series.tsv", sep="\t")
C = pd.read_csv(RES / "carrier_cohorts.tsv", sep="\t")
V = pd.read_csv(RES / "inflamed_variants.tsv", sep="\t")
K = pd.read_csv(RES / "composition_corr.tsv", sep="\t")
N = pd.read_csv(RES / "scan_null_bands.tsv", sep="\t")
B = pd.read_csv(RES / "other_band_auc.tsv", sep="\t")
P = pd.read_csv(RES / "processing_log.tsv", sep="\t")
nums = {}


def frac(k, n):
    return {"k": int(k), "n": int(n), "pct": 100.0 * k / n}


# ---------------------------------------------------------------- carrier cohorts
def crow(cohort, norm):
    r = C[(C.cohort == cohort) & (C.norm == norm)]
    if len(r) != 1:
        raise RuntimeError(f"missing {cohort} {norm}")
    return r.iloc[0]


car = {}
for key, cohort, prim, alt in (("v4", "GSE59216 HT-12 v4", "qnorm", "none"), ("v3", "GSE59216 HT-12 v3", "qnorm", "none"),
                               ("tcell", "GSE184790 T cells", "none", "qnorm"),
                               ("lcl", "GSE76922 lymphoblastoid lines", "none", "qnorm")):
    p, a = crow(cohort, prim), crow(cohort, alt)
    car[key] = dict(cohort=cohort, primary_norm=prim, n_del=int(p.n_del), n_ctrl=int(p.n_ctrl), n_genes=int(p.n_genes),
                    auc=float(p.auc), auc_alt=float(a.auc), del_primary=int(p.del_primary), ctrl_primary=int(p.ctrl_primary),
                    del_rescaled=int(p.del_rescaled), del_rescaled_qc=int(p.del_rescaled_qc),
                    ctrl_rescaled=int(p.ctrl_rescaled), ctrl_rescaled_qc=int(p.ctrl_rescaled_qc),
                    del_rescaled_alt=int(a.del_rescaled), del_rescaled_qc_alt=int(a.del_rescaled_qc),
                    median_reg_del=float(p.median_reg_del), median_rs_del=float(p.median_rs_del),
                    n_bands=int(p.n_bands), n_bands_auc_ge=int(p.n_bands_auc_ge), max_other_auc=float(p.max_other_auc),
                    n_bands_auc_ge_alt=int(a.n_bands_auc_ge), max_other_auc_alt=float(a.max_other_auc))
    car[key]["pct_bands_auc_ge"] = 100.0 * p.n_bands_auc_ge / p.n_bands
car["v3"]["median_centre_auc"] = float(crow("GSE59216 HT-12 v3", "median_centre").auc)
car["auc_range_primary"] = [min(car[k]["auc"] for k in ("v4", "v3", "tcell", "lcl")),
                            max(car[k]["auc"] for k in ("v4", "v3", "tcell", "lcl"))]
pooled_k = car["v4"]["del_rescaled_qc"] + car["v3"]["del_rescaled_qc"]
pooled_n = car["v4"]["n_del"] + car["v3"]["n_del"]
car["pooled_gse59216"] = frac(pooled_k, pooled_n)
car["pooled_gse59216_primary"] = frac(car["v4"]["del_primary"] + car["v3"]["del_primary"], pooled_n)
car["tcell_sens_pct"] = 100.0 * car["tcell"]["del_rescaled"] / car["tcell"]["n_del"]
car["tcell_rule_pass"] = bool(car["tcell"]["auc"] >= 0.90 and car["tcell"]["del_rescaled"] / car["tcell"]["n_del"] >= 0.70
                              and car["tcell"]["ctrl_rescaled"] / car["tcell"]["n_ctrl"] <= 0.05)
nums["carriers"] = car

# ---------------------------------------------------------------- scan
q = S[S.norm == "qnorm"]
nq = S[S.norm == "none"]


def by_label(df):
    g = df.groupby("label")[["n", "call_qc", "call_raw", "call_primary_qc"]].sum()
    return {lab: {"n": int(r.n), "calls": int(r.call_qc), "calls_raw": int(r.call_raw),
                  "calls_primary": int(r.call_primary_qc), "pct": 100.0 * r.call_qc / r.n} for lab, r in g.iterrows()}


blood_q = q[q.tissue == "blood"]
scan = dict(n_matrices=int(q.stem.nunique()), n_samples=int(q.n.sum()),
            n_blood_matrices=int(blood_q.stem.nunique()), n_blood_samples=int(blood_q.n.sum()),
            n_tissue_matrices=int(q[q.tissue != "blood"].stem.nunique()), n_tissue_samples=int(q[q.tissue != "blood"].n.sum()),
            n_tissue_hc=int(q[(q.tissue != "blood") & (q.label == "HC")].n.sum()),
            n_labels=int(q.label.nunique()), all=by_label(q), blood=by_label(blood_q), blood_noqn=by_label(nq[nq.tissue == "blood"]))
if set(TISSUE) - set(q.stem):
    raise RuntimeError("a tissue matrix was not scored")
for name, df in (("all", q), ("blood", blood_q), ("blood_noqn", nq[nq.tissue == "blood"])):
    d = df[df.label.isin(NONINFLAMED)]
    k, n = int(d.call_qc.sum()), int(d.n.sum())
    lo, hi = wilson(k, n)
    scan[f"noninflamed_{name}"] = dict(k=k, n=n, rate_pct=100.0 * k / n, wilson_lo_pct=100 * lo, wilson_hi_pct=100 * hi,
                                       hc_k=int(d[d.label == "HC"].call_qc.sum()), hc_n=int(d[d.label == "HC"].n.sum()),
                                       k_without_global_check=int(d.call_raw.sum()))
    p = df[df.label.isin(PSYCH)]
    scan[f"psych_{name}"] = frac(p.call_qc.sum(), p.n.sum())
    scan[f"psych_primary_{name}"] = frac(p.call_primary_qc.sum(), p.n.sum())
# sarcoidosis and tuberculosis: the batch-confounded series against the others
for lab in ("SARC", "TB"):
    d = q[q.label == lab]
    one = d[d.stem == "GSE34608-GPL6480"]
    rest = d[d.stem != "GSE34608-GPL6480"]
    scan[f"{lab}_gse34608"] = frac(one.call_qc.sum(), one.n.sum())
    scan[f"{lab}_other"] = frac(rest.call_qc.sum(), rest.n.sum())
    scan[f"{lab}_other_series"] = int(rest.stem.nunique())
h = q[(q.stem == "GSE34608-GPL6480") & (q.label == "HC")]
scan["HC_gse34608"] = frac(h.call_qc.sum(), h.n.sum())
# Kawasaki and SLE by series (with quantile normalisation, as scanned)
for stem in ("GSE68004", "GSE73461", "GSE49454", "GSE65391", "GSE22098", "GSE8650-GPL96"):
    for lab in ("KD", "SLE"):
        d = q[(q.stem == stem) & (q.label == lab)]
        if len(d):
            scan[f"{lab}_{stem}"] = frac(d.call_qc.sum(), d.n.sum())
            scan[f"{lab}_{stem}_median_reg"] = float(d.median_reg.iloc[0])
# sensitivity: quantile normalisation with ties broken in row order
st = S[S.norm == "qnorm_stable"].groupby("label").call_qc.sum()
qq = q.groupby("label").call_qc.sum()
scan["stable_ties_changes"] = {lab: [int(qq[lab]), int(st[lab])] for lab in qq.index if qq[lab] != st[lab]}
scan["stable_ties_total_calls"] = [int(qq.sum()), int(st.sum())]
# band-adjusted score (exploratory)
adj = q.groupby("label")[["n", "call_adj_qc"]].sum()
scan["adjusted"] = {lab: frac(adj.loc[lab, "call_adj_qc"], adj.loc[lab, "n"]) for lab in
                    ("DEL22Q11", "HC", "SCZ", "BD", "MDD", "KD", "SLE")}
# negative control: other cytobands' call rate among controls
scan["null_band_tests"] = int(len(N))
scan["null_band_hc_call_pct_mean"] = 100.0 * float(N.frac_calls_hc.mean())
scan["null_band_hc_call_pct_mean_blood"] = 100.0 * float(N[N.tissue == "blood"].frac_calls_hc.mean())
nums["scan"] = scan

# ---------------------------------------------------------------- processing variants in inflamed series
inf = {}
for stem in ("GSE68004", "GSE73461", "GSE49454", "GSE65391"):
    lab = "KD" if stem in ("GSE68004", "GSE73461") else "SLE"
    d = V[(V.stem == stem) & (V.label == lab)]
    default_t = "log2(x - min + 1)" if lab == "KD" else "as deposited"
    pick = lambda t, n: int(d[(d["transform"] == t) & (d.norm == n)].call_qc.iloc[0])  # noqa: E731
    inf[stem] = dict(label=lab, n=int(d.n.iloc[0]), qnorm=pick(default_t, "qnorm"), none=pick(default_t, "none"),
                     median_centre=pick(default_t, "median_centre"), min_all=int(d.call_qc.min()),
                     max_all=int(d.call_qc.max()), n_variants=int(len(d)))
    hc = V[(V.stem == stem) & (V.label == "HC")]
    inf[stem]["hc_max_calls"] = int(hc.call_qc.max())
    inf[stem]["n_hc"] = int(hc.n.iloc[0])
v4n = S[(S.stem == "GSE59216-GPL10558") & (S.label == "DEL22Q11")].set_index("norm")
inf["GSE59216_v4_carriers"] = dict(qnorm=int(v4n.loc["qnorm", "call_qc"]), none=int(v4n.loc["none", "call_qc"]),
                                   n=int(v4n.loc["qnorm", "n"]))
inf["kd_two_series"] = dict(qnorm=inf["GSE68004"]["qnorm"] + inf["GSE73461"]["qnorm"],
                            none=inf["GSE68004"]["none"] + inf["GSE73461"]["none"],
                            n=inf["GSE68004"]["n"] + inf["GSE73461"]["n"])
nums["inflamed"] = inf

# composition proxy (exploratory)
kd = K[(K.label == "KD")]
sle = K[(K.label == "SLE")]
hcb = K[(K.label == "HC") & (K.tissue == "blood")]
nums["composition"] = dict(kd_rho={r.stem: float(r.rho) for r in kd.itertuples()},
                           kd_median_proxy={r.stem: float(r.median_ly_minus_ne) for r in kd.itertuples()},
                           sle_rho_sig_range=[float(sle[sle.p < 0.05].rho.min()), float(sle[sle.p < 0.05].rho.max())],
                           sle_n_sig=int((sle.p < 0.05).sum()), sle_n=int(len(sle)),
                           hc_blood_rho_median=float(hcb.rho.median()), hc_blood_n=int(len(hcb)),
                           carriers_v4_rho=float(K[(K.stem == "GSE59216-GPL10558") & (K.label == "DEL22Q11")].rho.iloc[0]))

# ---------------------------------------------------------------- positive predictive value
# Sensitivities count only calls that also pass the global check, as the false calls do (pooled_k already does; for the
# T cells that leaves 1 of 13 carriers, against 4 of 13 without the check).
sens = {"gse59216": pooled_k / pooled_n, "tcell": car["tcell"]["del_rescaled_qc"] / car["tcell"]["n_del"]}
prevs = {"1/2000": 1 / 2000, "1/3000": 1 / 3000, "1/4000": 1 / 4000, "1/6000": 1 / 6000, "0.5%": 0.005}
rows, ppvj = [], {}
for fname in ("blood", "all"):
    fr = scan[f"noninflamed_{fname}"]
    f, lo, hi = fr["k"] / fr["n"], fr["wilson_lo_pct"] / 100, fr["wilson_hi_pct"] / 100
    for sname, s in sens.items():
        for pname, p in prevs.items():
            val, low, high = ppv(s, f, p), ppv(s, hi, p), (ppv(s, lo, p) if lo > 0 else 1.0)
            rows.append(dict(false_calls=fname, f=f"{fr['k']}/{fr['n']}", sensitivity=sname, sens=s, prevalence=pname,
                             ppv=val, ppv_low=low, ppv_high=high,
                             true_per_10000=1e4 * s * p, false_per_10000=1e4 * f * (1 - p)))
            ppvj[f"{fname}|{sname}|{pname}"] = {"ppv_pct": 100 * val, "low_pct": 100 * low, "high_pct": 100 * high}
pd.DataFrame(rows).to_csv(RES / "ppv.tsv", sep="\t", index=False, float_format="%.6g")
nums["ppv"] = ppvj
# prevalence at which a call becomes more likely right than wrong (PPV = 50%), blood false-call rate
fb = scan["noninflamed_blood"]["k"] / scan["noninflamed_blood"]["n"]
s = sens["gse59216"]
p50 = fb / (s + fb)
nums["ppv_even_prevalence_pct"] = 100 * p50
# T-cell sensitivity counting only calls that also pass the global check, as the false calls do
s_qc = car["tcell"]["del_rescaled_qc"] / car["tcell"]["n_del"]
nums["ppv_tcell_global_check_pct"] = {pn: 100 * ppv(s_qc, fb, prevs[pn]) for pn in ("1/4000", "0.5%")}
# the same with the global check applied on neither side: 4 of 13 carriers against the unchecked false calls
s_raw = car["tcell"]["del_rescaled"] / car["tcell"]["n_del"]
fb_raw = scan["noninflamed_blood"]["k_without_global_check"] / scan["noninflamed_blood"]["n"]
nums["ppv_tcell_no_global_check_pct"] = {pn: 100 * ppv(s_raw, fb_raw, prevs[pn]) for pn in ("1/4000", "0.5%")}
nums["ppv_even_one_in"] = 1 / p50
nums["processing"] = dict(n_matrices=int(len(P)))

(HERE / "numbers.json").write_text(json.dumps(nums, indent=1, sort_keys=True) + "\n")
print(json.dumps({k: nums["scan"][k] for k in ("noninflamed_all", "noninflamed_blood", "noninflamed_blood_noqn")}, indent=1))
print(json.dumps(ppvj, indent=1))

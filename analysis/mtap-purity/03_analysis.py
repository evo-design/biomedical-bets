#!/usr/bin/env python3
"""All statistics of the page, from the per-sample table (01) and the gene scan (02).

Cohorts (TCGA PanCanAtlas primary tumours, one per patient; common.load_samples):
  H   the headline cohort (common.h1_cohort): GISTIC2 MTAP call -2 (deep deletion) or 0 (neutral), ABSOLUTE purity
      present, cancer types with >= 3 of each class. Model: log2(EB++ + 1) RNA on type-by-class intercepts plus
      class-specific purity slopes (per 10 purity points), HC3 errors. "Interaction" = deleted minus neutral slope.
  A   ABSOLUTE cohort: ABSOLUTE call status "called", all eight MTAP coding-exon centres covered. Clonal homozygous
      deletion = total copy number 0 at all eight ("full"); no deletion = 0 at none ("none"); partial ones are left out.

Writes results/*.tsv and results/stats.json (read by 04_numbers.py and the figure scripts).
"""
import json

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import fisher_exact, mannwhitneyu
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold

from common import DL, MARKERS, RES, h1_cohort, load_samples, wilson

BINS = [0, 0.4, 0.6, 0.8, 1.0]
BIN_LABELS = ["<=0.4", "0.4-0.6", "0.6-0.8", ">0.8"]


def interaction(x, y, slope="p10"):
    m = smf.ols(f"{y} ~ C(type):C(cls) + {slope} + {slope}:isdel - 1", data=x).fit(cov_type="HC3")
    lo, hi = m.conf_int().loc[f"{slope}:isdel"]
    return {"n": int(len(x)), "n_del": int(x["isdel"].sum()), "n_types": int(x["type"].nunique()),
            "neutral_slope": float(m.params[slope]), "interaction": float(m.params[f"{slope}:isdel"]),
            "lo": float(lo), "hi": float(hi), "p": float(m.pvalues[f"{slope}:isdel"])}


def per_type(x):
    rows = []
    for t, s in x.groupby("type"):
        s = s.reset_index(drop=True)
        m = smf.ols("rna_MTAP ~ isdel + p10 + p10:isdel", data=s).fit(cov_type="HC3")
        lo, hi = m.conf_int().loc["p10:isdel"]
        rows.append({"type": t, "n_del": int(s["isdel"].sum()), "n_neutral": int((1 - s["isdel"]).sum()),
                     "interaction": m.params["p10:isdel"], "lo": lo, "hi": hi})
    return pd.DataFrame(rows).sort_values("type").reset_index(drop=True)


def headline(d, out):
    x = h1_cohort(d)
    H = {g: interaction(x, f"rna_{g}") for g in ["MTAP", "CDKN2A", "RPLP0"]}
    H["MTAP_without_GBM"] = interaction(x[x["type"] != "GBM"].reset_index(drop=True), "rna_MTAP")
    H["MTAP_called_only"] = interaction(x[x["abs_call"] == "called"].reset_index(drop=True), "rna_MTAP")
    H["MTAP_purity_ge_0.5"] = interaction(x[x["purity"] >= 0.5].reset_index(drop=True), "rna_MTAP")
    pt = per_type(x)
    pt.to_csv(RES / "per_type_interaction.tsv", sep="\t", index=False, float_format="%.4f")
    H["types_negative"] = int((pt["interaction"] < 0).sum())
    H["types_ge20"] = int((pt["n_del"] >= 20).sum())
    H["types_ge20_negative"] = int(((pt["n_del"] >= 20) & (pt["interaction"] < 0)).sum())
    H["types_ge20_ci_below_0"] = int(((pt["n_del"] >= 20) & (pt["hi"] < 0)).sum())
    H["n_neutral"] = int(len(x) - x["isdel"].sum())
    out["headline"] = H

    # leukocyte fraction (DNA methylation) in place of purity, same cohort and model
    y = x.dropna(subset=["leuk_frac"]).reset_index(drop=True)
    y["lf10"] = y["leuk_frac"] * 10
    out["leukocyte"] = {"MTAP": interaction(y, "rna_MTAP", "lf10"), "RPLP0": interaction(y, "rna_RPLP0", "lf10"),
                        "MTAP_without_GBM": interaction(y[y["type"] != "GBM"].reset_index(drop=True), "rna_MTAP", "lf10")}
    # benign-cell markers: within-type correlation with MTAP, deleted versus neutral
    rows = []
    for subset, s in [("all", x), ("without_GBM", x[x["type"] != "GBM"]), ("GBM", x[x["type"] == "GBM"])]:
        for g in MARKERS:
            for cls, c in s.groupby("cls"):
                a = c["rna_MTAP"] - c.groupby("type")["rna_MTAP"].transform("mean")
                b = c[f"rna_{g}"] - c.groupby("type")[f"rna_{g}"].transform("mean")
                rr = float(np.corrcoef(a, b)[0, 1])
                n = len(c)
                zz = np.arctanh(rr)
                se = 1 / np.sqrt(n - 3 - c["type"].nunique() + 1)
                rows.append({"subset": subset, "marker": g, "compartment": MARKERS[g], "class": cls, "n": n, "r": rr,
                             "lo": float(np.tanh(zz - 1.96 * se)), "hi": float(np.tanh(zz + 1.96 * se))})
    mk = pd.DataFrame(rows)
    mk.to_csv(RES / "marker_correlations.tsv", sep="\t", index=False, float_format="%.4f")
    return x


def absolute(d, out):
    a = d[(d["abs_call"] == "called") & d["rna_MTAP"].notna() & d["type"].notna() & d["purity"].notna()
          & d["mtap_abs"].isin(["full", "none"])].copy().reset_index(drop=True)
    a["hd"] = (a["mtap_abs"] == "full").astype(int)
    a["lin"] = 2 ** a["rna_MTAP"] - 1
    neu = a[(a["hd"] == 0) & (a["gistic_MTAP"] == 0)]
    ref = neu.groupby("type")["lin"].median()
    hd = a[a["hd"] == 1].copy()
    hd["frac"] = hd["lin"] / hd["type"].map(ref)
    hd["nontumour"] = 1 - hd["purity"]
    hd = hd.dropna(subset=["frac"]).reset_index(drop=True)
    A = {"n_hd": int(len(hd)), "n_types_hd": int(hd["type"].nunique()), "median_frac": float(hd["frac"].median()),
         "n_hd_purity_lt_0.2": int((hd["purity"] < 0.2).sum()), "n_hd_purity_le_0.4": int((hd["purity"] <= 0.4).sum()),
         "q25_frac": float(hd["frac"].quantile(0.25)), "q75_frac": float(hd["frac"].quantile(0.75))}
    for lab, s in [("all", hd), ("without_GBM", hd[hd["type"] != "GBM"])]:
        m = smf.ols("frac ~ nontumour", data=s.reset_index(drop=True)).fit(cov_type="HC3")
        ci = m.conf_int()
        A[f"fit_{lab}"] = {"n": int(len(s)), "intercept": float(m.params["Intercept"]), "int_lo": float(ci.loc["Intercept", 0]),
                           "int_hi": float(ci.loc["Intercept", 1]), "slope": float(m.params["nontumour"]),
                           "slope_lo": float(ci.loc["nontumour", 0]), "slope_hi": float(ci.loc["nontumour", 1]),
                           "spearman_purity": float(s[["frac", "purity"]].corr(method="spearman").iloc[0, 1])}
    # partial effect of leukocyte fraction on the residual, given purity
    s = hd.dropna(subset=["leuk_frac"]).reset_index(drop=True)
    m = smf.ols("frac ~ nontumour + leuk_frac", data=s).fit(cov_type="HC3")
    ci = m.conf_int()
    A["fit_with_leuk"] = {"n": int(len(s)), "leuk": float(m.params["leuk_frac"]), "leuk_lo": float(ci.loc["leuk_frac", 0]),
                          "leuk_hi": float(ci.loc["leuk_frac", 1]), "nontumour": float(m.params["nontumour"]),
                          "nontumour_lo": float(ci.loc["nontumour", 0]), "nontumour_hi": float(ci.loc["nontumour", 1])}
    rows = []
    for t, g in hd.groupby("type"):
        if len(g) >= 15:
            m = smf.ols("frac ~ nontumour", data=g.reset_index(drop=True)).fit(cov_type="HC3")
            ci = m.conf_int()
            rows.append({"type": t, "n": len(g), "intercept": m.params["Intercept"], "slope": m.params["nontumour"],
                         "slope_lo": ci.loc["nontumour", 0], "slope_hi": ci.loc["nontumour", 1],
                         "median_frac": g["frac"].median(), "median_purity": g["purity"].median()})
    ft = pd.DataFrame(rows)
    ft.to_csv(RES / "residual_fit_by_type.tsv", sep="\t", index=False, float_format="%.4f")
    A["types_ge15"] = int(len(ft))
    A["types_ge15_slope_ci_above_0"] = int((ft["slope_lo"] > 0).sum())
    hd["bin"] = pd.cut(hd["purity"], BINS, labels=BIN_LABELS)
    tb = hd.groupby("bin", observed=True)["frac"].describe(percentiles=[0.25, 0.5, 0.75])[["count", "25%", "50%", "75%"]]
    tb.columns = ["n", "q25", "median", "q75"]
    tb.to_csv(RES / "residual_by_purity.tsv", sep="\t", float_format="%.4f")
    A["by_bin"] = {k: {c: float(v) for c, v in row.items()} for k, row in tb.iterrows()}
    hd[["sample", "type", "purity", "leuk_frac", "frac"]].sort_values("sample").to_csv(
        RES / "residual_hd_tumours.tsv", sep="\t", index=False, float_format="%.5f")
    out["absolute"] = A
    return a


def screen(a, out):
    """RNA screen for clonal homozygous deletion: per-type threshold at 95% specificity, sensitivity by purity."""
    cnt = a.groupby("type")["hd"].sum()
    s = a[a["type"].isin(cnt[cnt >= 5].index)].copy().reset_index(drop=True)
    neg = s[s["hd"] == 0]
    thr = neg.groupby("type")["rna_MTAP"].quantile(0.05)
    med = neg.groupby("type")["rna_MTAP"].median()
    sd = neg.groupby("type")["rna_MTAP"].std()
    s["thr"] = s["type"].map(thr)
    s["call"] = (s["rna_MTAP"] <= s["thr"]).astype(int)
    s["z"] = (s["rna_MTAP"] - s["type"].map(med)) / s["type"].map(sd)
    mk = [f"rna_{g}" for g in MARKERS]
    s["benign"] = sum((s[c] - s.groupby("type")[c].transform("mean")) / s.groupby("type")[c].transform("std") for c in mk) / len(mk)
    s["bin"] = pd.cut(s["purity"], BINS, labels=BIN_LABELS)

    # purity-aware and marker-aware rules: 5-fold cross-validated logistic predictions, pooled threshold at 95% spec
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=0)
    feats = {"rna": ["z"], "rna_purity": ["z", "purity", "z_x_purity"], "rna_markers": ["z", "benign", "z_x_benign"]}
    s["z_x_purity"] = s["z"] * s["purity"]
    s["z_x_benign"] = s["z"] * s["benign"]
    for name, cols in feats.items():
        pred = np.zeros(len(s))
        for tr, te in skf.split(s[cols], s["hd"]):
            lr = LogisticRegression(C=1e6, max_iter=2000).fit(s.loc[tr, cols], s.loc[tr, "hd"])
            pred[te] = lr.predict_proba(s.loc[te, cols])[:, 1]
        cut = np.quantile(pred[s["hd"].to_numpy() == 0], 0.95)
        s[f"call_{name}"] = (pred > cut).astype(int)

    rows = []
    for rule in ["call", "call_rna", "call_rna_purity", "call_rna_markers"]:
        for b, g in list(s.groupby("bin", observed=True)) + [("all", s)]:
            p, n_ = g[g["hd"] == 1], g[g["hd"] == 0]
            k = int(p[rule].sum())
            lo, hi = wilson(k, len(p))
            rows.append({"rule": rule, "bin": b, "n_pos": len(p), "detected": k, "sens": k / len(p) if len(p) else np.nan,
                         "lo": lo, "hi": hi, "n_neg": len(n_), "spec": 1 - n_[rule].mean()})
    tab = pd.DataFrame(rows)
    tab.to_csv(RES / "screen_by_purity.tsv", sep="\t", index=False, float_format="%.4f")
    S = {"n_types": int(s["type"].nunique()), "n_pos": int(s["hd"].sum()), "n_neg": int((1 - s["hd"]).sum())}
    t = tab.set_index(["rule", "bin"])
    for rule in ["call", "call_rna", "call_rna_purity", "call_rna_markers"]:
        S[rule] = {b: {c: (float(v) if not isinstance(v, str) else v) for c, v in t.loc[(rule, b)].items()}
                   for b in BIN_LABELS + ["all"]}
    lowp = s[(s["hd"] == 1) & (s["purity"] <= 0.4)]
    highp = s[(s["hd"] == 1) & (s["purity"] > 0.6)]
    S["fisher_low_vs_high"] = float(fisher_exact([[int(lowp["call"].sum()), int(len(lowp) - lowp["call"].sum())],
                                                  [int(highp["call"].sum()), int(len(highp) - highp["call"].sum())]])[1])
    S["low_n"], S["low_detected"] = int(len(lowp)), int(lowp["call"].sum())
    gl, gh = lowp[lowp["gistic_MTAP"] == -2], highp[highp["gistic_MTAP"] == -2]
    S["gistic_concordant_low"] = [int(gl["call"].sum()), int(len(gl))]
    S["gistic_concordant_high"] = [int(gh["call"].sum()), int(len(gh))]
    S["high_n"], S["high_detected"] = int(len(highp)), int(highp["call"].sum())
    # Newcombe interval for the difference in sensitivity (high minus low purity)
    p1, p2 = highp["call"].mean(), lowp["call"].mean()
    l1, u1 = wilson(int(highp["call"].sum()), len(highp))
    l2, u2 = wilson(int(lowp["call"].sum()), len(lowp))
    S["sens_drop"] = float(p1 - p2)
    S["sens_drop_lo"] = float(p1 - p2 - np.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2))
    S["sens_drop_hi"] = float(p1 - p2 + np.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2))
    # missed deletions: how far above the threshold, and their purity
    missed = s[(s["hd"] == 1) & (s["call"] == 0)]
    S["missed_n"] = int(len(missed))
    S["missed_median_purity"] = float(missed["purity"].median())
    S["detected_median_purity"] = float(s.loc[(s["hd"] == 1) & (s["call"] == 1), "purity"].median())
    S["missed_vs_detected_purity_mwu_p"] = float(mannwhitneyu(missed["purity"], s.loc[(s["hd"] == 1) & (s["call"] == 1), "purity"]).pvalue)
    # pancreatic adenocarcinoma
    pa = s[s["type"] == "PAAD"]
    pp = pa[pa["hd"] == 1]
    S["PAAD"] = {"n": int(len(pa)), "n_hd": int(len(pp)), "median_purity_all": float(pa["purity"].median()),
                 "median_purity_hd": float(pp["purity"].median()), "detected": int(pp["call"].sum()),
                 "detected_ci": list(wilson(int(pp["call"].sum()), len(pp))),
                 "detected_purity_aware": int(pp["call_rna_purity"].sum()),
                 "spec": float(1 - pa.loc[pa["hd"] == 0, "call"].mean()),
                 "spec_purity_aware": float(1 - pa.loc[pa["hd"] == 0, "call_rna_purity"].mean()),
                 "missed_median_purity": float(pp.loc[pp["call"] == 0, "purity"].median()),
                 "detected_median_purity": float(pp.loc[pp["call"] == 1, "purity"].median())}
    rows = []
    for t, g in s.groupby("type"):
        p_ = g[g["hd"] == 1]
        lo, hi = wilson(int(p_["call"].sum()), len(p_))
        rows.append({"type": t, "n_pos": len(p_), "detected": int(p_["call"].sum()), "sens": p_["call"].mean(), "lo": lo, "hi": hi,
                     "median_purity_pos": p_["purity"].median(), "median_purity_all": g["purity"].median(),
                     "detected_purity_aware": int(p_["call_rna_purity"].sum())})
    bt = pd.DataFrame(rows)
    bt.to_csv(RES / "screen_by_type.tsv", sep="\t", index=False, float_format="%.4f")
    S["types_sens_lt_0.9"] = bt.loc[bt["sens"] < 0.9, "type"].tolist()
    S["sens_without_PAAD_low"] = float(s[(s["hd"] == 1) & (s["purity"] <= 0.4) & (s["type"] != "PAAD")]["call"].mean())
    S["n_without_PAAD_low"] = int(((s["hd"] == 1) & (s["purity"] <= 0.4) & (s["type"] != "PAAD")).sum())
    S["detected_without_PAAD_low"] = int(s[(s["hd"] == 1) & (s["purity"] <= 0.4) & (s["type"] != "PAAD")]["call"].sum())
    S["median_purity_by_type"] = {t: float(v) for t, v in s.groupby("type")["purity"].median().sort_index().items()}
    out["screen"] = S
    s[["sample", "type", "purity", "hd", "rna_MTAP", "thr", "z", "benign", "call", "call_rna", "call_rna_purity", "call_rna_markers"]] \
        .sort_values("sample").to_csv(RES / "screen_tumours.tsv", sep="\t", index=False, float_format="%.5f")


def gene_scan(out):
    g = pd.read_csv(RES / "gene_scan.tsv", sep="\t")
    h = pd.read_csv(DL / "hgnc" / "hgnc_complete_set.txt", sep="\t", usecols=["symbol", "location", "prev_symbol", "alias_symbol"],
                    dtype=str)
    loc = dict(zip(h["symbol"], h["location"]))
    for col in ["prev_symbol", "alias_symbol"]:
        for sym, lc, other in zip(h["symbol"], h["location"], h[col]):
            if isinstance(other, str):
                for o in other.split("|"):
                    loc.setdefault(o, lc)
    g["location"] = g["gene"].map(loc)
    g["chr9p"] = g["location"].fillna("").str.match(r"^9p")
    mt = g.set_index("gene").loc["MTAP", "interaction"]
    ctrl = g[g["location"].notna() & ~g["chr9p"]]
    G = {"n_scanned": int(len(g)), "n_located": int(g["location"].notna().sum()), "n_control": int(len(ctrl)),
         "n_9p": int(g["chr9p"].sum()), "control_more_negative_than_MTAP": int((ctrl["interaction"] <= mt).sum()),
         "control_median": float(ctrl["interaction"].median()),
         "control_q01": float(ctrl["interaction"].quantile(0.01)), "control_q99": float(ctrl["interaction"].quantile(0.99)),
         "control_sd": float(ctrl["interaction"].std()),
         "rank_MTAP_all": int((g["interaction"] < mt).sum()) + 1,
         "more_negative_genes": g.loc[g["interaction"] < mt].sort_values("interaction")["gene"].tolist()}
    G["MTAP_z"] = float((mt - ctrl["interaction"].mean()) / ctrl["interaction"].std())
    out["gene_scan"] = G
    g[["gene", "location", "chr9p", "median_log2", "interaction", "lo", "hi"]].to_csv(
        RES / "gene_scan_annotated.tsv", sep="\t", index=False, float_format="%.5f")


def main():
    d = load_samples()
    out = {"n_primary_patients": int(len(d))}
    headline(d, out)
    a = absolute(d, out)
    screen(a, out)
    gene_scan(out)
    with open(RES / "stats.json", "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()

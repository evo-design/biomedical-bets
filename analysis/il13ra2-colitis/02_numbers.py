"""Collect every number shown on the il13ra2-colitis page into numbers.json (rounded in code).

Reads analysis/il13ra2-colitis/results/ only.

    python3 -I analysis/il13ra2-colitis/02_numbers.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402

HERE = REPO / "analysis" / "il13ra2-colitis"
RES = HERE / "results"
C = pd.read_csv(RES / "contrasts.tsv", sep="\t")
S = pd.read_csv(RES / "samples.tsv", sep="\t")
G = pd.read_csv(RES / "gtex_il13ra2.tsv", sep="\t")
summ = json.load(open(RES / "summary.json"))
P, E, SC = summ["paired"], summ["extra"], summ["scale_check"]


def row(cohort, measure):
    r = C[(C.cohort == cohort) & (C.measure == measure)]
    assert len(r) == 1, (cohort, measure)
    return r.iloc[0]


def r2(x, d=2):
    return float(round(float(x), d))


def contrast(cohort, with_adjusted=True):
    i, s = row(cohort, "IL13RA2"), row(cohort, "S100A8")
    out = dict(n_nonresponders=int(i.n_case), n_responders=int(i.n_ref), diff_log2=r2(i["diff"], 3),
               diff_log2_2dp=r2(i["diff"], 2), auroc=r2(i.auc, 3), auroc_lo=r2(i.lo, 3), auroc_hi=r2(i.hi, 3),
               p=float(f"{i.p:.2g}"), s100a8_auroc=r2(s.auc, 3), fap_auroc=r2(row(cohort, "FAP").auc, 3))
    if with_adjusted:
        a = row(cohort, "IL13RA2_adjusted")
        out.update(adjusted_log2=r2(a["diff"], 2), adjusted_lo=r2(a.lo, 2), adjusted_hi=r2(a.hi, 2))
    return out


N = {}
# ------------------------------------------------------------------ UNIFI
u, s8 = row("GSE206285_UC_vs_healthy", "IL13RA2"), row("GSE206285_UC_vs_healthy", "S100A8")
N["unifi"] = dict(
    n_uc=int(u.n_case), n_healthy=int(u.n_ref), auroc=r2(u.auc, 3), auroc_4dp=r2(u.auc, 4),
    auroc_lo=r2(u.lo, 3), auroc_hi=r2(u.hi, 3), mean_diff_log2=r2(u["diff"], 2),
    fold_mean_diff=r2(2 ** u["diff"], 1),
    n_uc_above_max_control=E["unifi_n_uc_above_max_control"],
    pct_uc_above_max_control=r2(100 * E["unifi_n_uc_above_max_control"] / u.n_case, 1),
    s100a8_auroc=r2(s8.auc, 3), s100a8_n_above_max_control=E["unifi_n_uc_above_max_control_s100a8"],
    spearman_il13ra2_s100a8=r2(E["unifi_spearman_il13ra2_s100a8_uc"], 2),
    n_ustekinumab=int(sum(v for k, v in E["unifi_treatments"].items() if k.startswith("Ustekinumab"))),
    n_placebo=int(E["unifi_treatments"]["Placebo IV"]),
)
for arm in ["pooled", "ustekinumab", "placebo"]:
    i, s = row(f"GSE206285_healing_{arm}", "IL13RA2"), row(f"GSE206285_healing_{arm}", "S100A8")
    N["unifi"][f"healing_{arm}"] = dict(n_no_healing=int(i.n_case), n_healing=int(i.n_ref), auroc=r2(i.auc, 3),
                                        s100a8_auroc=r2(s.auc, 3))
N["unifi"]["n_with_healing_label"] = N["unifi"]["healing_pooled"]["n_no_healing"] + N["unifi"]["healing_pooled"]["n_healing"]

# ------------------------------------------------------------------ paired sites and scale check
il = P["IL13RA2"]
N["paired"] = dict(
    n_patients=il["n"], n_positive=il["n_positive"], median_log2=r2(il["median_log2"], 3),
    median_log2_2dp=r2(il["median_log2"], 2), fold_median=r2(2 ** il["median_log2"], 1),
    min_log2=r2(il["min_log2"], 3), max_log2=r2(il["max_log2"], 3), wilcoxon_p=r2(il["wilcoxon_p"], 4),
    median_diff_deposited_scale=r2(il["median_linear_diff"], 2),
    n_same_batch=P["IL13RA2_same_batch"]["n"], n_same_batch_positive=P["IL13RA2_same_batch"]["n_positive"],
    same_batch_median_log2=r2(P["IL13RA2_same_batch"]["median_log2"], 2),
    s100a8_median_log2=r2(P["S100A8"]["median_log2"], 2), s100a8_n_positive=P["S100A8"]["n_positive"],
    fap_median_log2=r2(P["FAP"]["median_log2"], 2), fap_n_positive=P["FAP"]["n_positive"],
    n_inflamed_samples=P["unpaired"]["n_inflamed"], n_uninflamed_samples=P["unpaired"]["n_uninflamed"],
    n_uc_sigmoid_samples=P["unpaired"]["n_inflamed"] + P["unpaired"]["n_uninflamed"],
    unpaired_auroc=r2(P["unpaired"]["auc_il13ra2"], 3), unpaired_s100a8_auroc=r2(P["unpaired"]["auc_s100a8"], 3),
    n_uc_sigmoid_patients=P["unpaired"]["n_patients"],
    n_healthy_sigmoid=P["healthy_sigmoid"]["n"],
    auroc_uninflamed_vs_healthy=r2(P["auc_uninflamed_vs_healthy_sigmoid"], 2),
    auroc_inflamed_vs_healthy=r2(P["auc_inflamed_vs_healthy_sigmoid"], 2),
    # one positive pair is barely above zero
    smallest_positive_log2=r2(min(x for x in pd.read_csv(RES / "paired_sites.tsv", sep="\t").IL13RA2_log2_diff if x > 0), 3),
)
# two-sided Mann-Whitney tests of uninflamed and inflamed UC sigmoid sites against healthy sigmoid colon of the same
# series (one biopsy per patient or donor in each group)
g179 = S[S.cohort == "GSE179285"]
hc = g179[g179.group == "healthy_sigmoid"].IL13RA2
for site in ("uninflamed", "inflamed"):
    x = g179[g179.group == f"UC_sigmoid_{site}"].IL13RA2
    a = float(((x.values[:, None] > hc.values[None, :]) + 0.5 * (x.values[:, None] == hc.values[None, :])).mean())
    assert abs(a - P[f"auc_{site}_vs_healthy_sigmoid"]) < 1e-9, site  # same samples as the AUROC in 01_expression.py
    N["paired"][f"mwu_p_{site}_vs_healthy"] = float(f"{mannwhitneyu(x, hc, alternative='two-sided').pvalue:.2g}")
N["scale_check"] = dict(n_values=SC["n_values"], n_nonpositive=SC["n_nonpositive"], median=r2(SC["median"], 3),
                        max=int(round(SC["max"])), n_probes=SC["n_probes"], n_samples=SC["n_samples"])

# ------------------------------------------------------------------ follow-up cohorts
N["leuven_ifx"] = contrast("GSE16879_IFX_after")
N["leuven_ifx"].update(n_colon_controls=E["leuven_n_colon_controls"],
                       nr_above_max_control=E["leuven_after_nr_above_max_control"],
                       r_above_max_control=E["leuven_after_r_above_max_control"])
rc = row("GSE16879_IFX_after_R_vs_control", "IL13RA2")
N["leuven_ifx"].update(r_vs_control_auroc=r2(rc.auc, 2), r_vs_control_diff_log2=r2(rc["diff"], 2))
N["leuven_ifx_before"] = contrast("GSE16879_IFX_before")
N["act1_ifx"] = contrast("GSE23597_IFX_w8")
N["vdz"] = contrast("GSE73661_VDZ_w6")
hv = row("GSE73661_VDZ_w6_healed_vs_control", "IL13RA2")
N["vdz"].update(n_controls=E["vdz_n_controls"], healed_vs_control_auroc=r2(hv.auc, 2),
                healed_vs_control_diff_log2=r2(hv["diff"], 2), healed_above_max_control=E["vdz_healed_above_max_control"],
                active_above_max_control=E["vdz_active_above_max_control"])
N["golimumab"] = contrast("GSE92415_GOL_week6")
gc = row("GSE92415_GOL_w6_R_vs_control", "IL13RA2")
N["golimumab"].update(n_controls=E["gol_n_controls"], r_vs_control_auroc=r2(gc.auc, 2),
                      r_vs_control_auroc_lo=r2(gc.lo, 2), r_vs_control_auroc_hi=r2(gc.hi, 2),
                      r_vs_control_diff_log2=r2(gc["diff"], 2), r_vs_control_p=float(f"{gc.p:.2g}"),
                      r_vs_control_s100a8_auroc=r2(row("GSE92415_GOL_w6_R_vs_control", "S100A8").auc, 2),
                      r_above_max_control=E["gol_w6_r_above_max_control"],
                      nr_above_max_control=E["gol_w6_nr_above_max_control"])
N["golimumab_week0"] = contrast("GSE92415_GOL_week0")
fu = [N[k] for k in ["leuven_ifx", "act1_ifx", "vdz", "golimumab"]]
N["followup"] = dict(n_cohorts=len(fu), auroc_min=min(x["auroc"] for x in fu), auroc_max=max(x["auroc"] for x in fu),
                     n_cohorts_s100a8_ge_il13ra2=int(sum(x["s100a8_auroc"] >= x["auroc"] for x in fu)),
                     n_adjusted_ci_includes_zero=int(sum(x["adjusted_lo"] < 0 < x["adjusted_hi"] for x in fu)))

# ------------------------------------------------------------------ GTEx v8 healthy tissues
def gt(t):
    r = G[G.tissue == t].iloc[0]
    return dict(median_tpm=r2(r.median_tpm, 2), rank=int(r["rank"]))


N["gtex"] = dict(n_tissues=int(len(G)), colon_transverse=gt("Colon_Transverse"), colon_sigmoid=gt("Colon_Sigmoid"),
                 testis=gt("Testis"), aorta=gt("Artery_Aorta"), pituitary=gt("Pituitary"),
                 fibroblasts=gt("Cells_Cultured_fibroblasts"),
                 n_tissues_above_1tpm=int((G.median_tpm > 1).sum()))

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))

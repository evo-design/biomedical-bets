"""Step 3: collect every number shown on the page into numbers.json (raw values plus derived ones)."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import COMPARATORS, EXTRA, FOCUS, HERE, MAIN, RES  # noqa: E402

GC, FG = "GWAS Catalog", "FinnGen"
thr = pd.read_csv(RES / "thresholds.tsv", sep="\t").set_index("key")["value"]
C = pd.read_csv(RES / "class_rates.tsv", sep="\t")
R = pd.read_csv(RES / "ratios.tsv", sep="\t")
S = pd.read_csv(RES / "strata.tsv", sep="\t")
A = pd.read_csv(RES / "ad_subgroups.tsv", sep="\t").set_index("subgroup")
P = pd.read_csv(RES / "pip_control.tsv", sep="\t").set_index("cls")
SC = pd.read_csv(RES / "study_counts.tsv", sep="\t")

gc = C[C.src == GC].set_index("cls")
fg = C[C.src == FG].set_index("cls")
names = [k for k, _ in MAIN]
allc = names + [k for k, _ in EXTRA]
if sorted(gc.index) != sorted(allc):
    raise RuntimeError("GWAS Catalog classes missing from class_rates.tsv")


def f(x):
    return None if pd.isna(x) else float(x)


N = {"thresholds": {k: float(thr[k]) for k in ["mam_P50", "mam_P95", "pri_P50", "pri_P95", "pri_P99", "genome_psc_rate"]}}
N["thresholds"]["n_random"] = int(thr["n_random"])
N["thresholds"]["n_both"] = int(thr["n_both"])
N["thresholds"]["genome_psc_per_1000"] = 1000 * float(thr["genome_psc_rate"])

# inputs
sc = SC.set_index(["cls", "src"]).n_studies
N["inputs"] = {
    "n_classes": len(allc), "n_classes_other": len(allc) - 2,
    "n_studies_named_gc": int(sum(sc.get((c, GC), 0) for c in names)),
    "n_studies_named_fg": int(sum(sc.get((c, FG), 0) for c in names)),
    "n_sets_named": int(C[C.cls.isin(names)].n_sets.sum()),
    "n_studies_all_gc": int(SC[SC.src == GC].n_studies.sum()),          # class-assigned, before credible sets
    "n_studies_with_sets_gc": int(gc.n_studies.sum()),                   # studies that contribute scored sets
    "n_studies_with_sets_gc_thousands_floor": int(gc.n_studies.sum()) // 1000 * 1000,
    "n_sets_all_gc": int(gc.n_sets.sum()),
    "n_studies_AD_gc": int(gc.loc["AD", "n_studies"]), "n_studies_PD_gc": int(gc.loc["PD", "n_studies"]),
}

# class rates (GWAS Catalog)
cl = {}
for c in allc:
    x = gc.loc[c]
    cl[c] = {"psc": f(x.psc), "lo": f(x.psc_lo), "hi": f(x.psc_hi), "n_sets": int(x.n_sets), "n_loci": int(x.n_loci),
             "n_studies": int(x.n_studies), "rank_low": int(x.rank_low), "oe": f(x.oe), "exp_bg": f(x.exp_bg),
             "share_unc": f(x.share_unc), "share_conm": f(x.share_conm), "cond": f(x.cond_pri_given_unc),
             "pipmass": f(x.psc_pipmass), "sum_pip": f(x.sum_pip), "frac_pics": f(x.frac_pics),
             "psc_per_1000": 1000 * float(x.psc), "psc_vs_genome": float(x.psc / thr["genome_psc_rate"])}
N["classes"] = cl
# rank of each class's expected regional psc density among the GWAS Catalog classes (1 = sparsest regions)
exp_rank = gc.exp_bg.rank(method="min")
for c in allc:
    cl[c]["exp_bg_rank_low"] = int(exp_rank[c])
comp = gc.loc[COMPARATORS]
others = gc.drop(index=FOCUS)
N["comparators"] = {
    "psc_min": float(comp.psc.min()), "psc_max": float(comp.psc.max()),
    "oe_median": float(comp.oe.median()), "oe_min": float(comp.oe.min()), "oe_max": float(comp.oe.max()),
    "share_unc_min": float(comp.share_unc.min()), "share_unc_max": float(comp.share_unc.max()),
    "cond_min": float(comp.cond_pri_given_unc.min()), "cond_max": float(comp.cond_pri_given_unc.max()),
    "share_conm_min": float(comp.share_conm.min()), "share_conm_max": float(comp.share_conm.max()),
    "exp_bg_min": float(comp.exp_bg.min()), "exp_bg_max": float(comp.exp_bg.max()),
    "top_min": None, "top_max": None,
}
low3 = others.sort_values("psc").head(3)
N["others"] = {"lowest_other_psc": float(others.psc.min()), "lowest_other_cls": str(others.psc.idxmin()),
               "third_lowest_other_psc": float(low3.psc.iloc[-1]),
               "highest_psc": float(gc.psc.max()), "highest_cls": str(gc.psc.idxmax()),
               "n_other_below_AD": int((others.psc <= gc.loc["AD", "psc"]).sum()),
               "neuro_other": {c: float(gc.loc[c, "psc"]) for c in ["ALS", "EPI", "MIGRAINE", "MS", "STROKE"]}}
# expected PIP mass on psc bases at the immune and comparator-median rates
N["pipmass"] = {}
for c in FOCUS:
    N["pipmass"][c] = {"observed": float(gc.loc[c, "psc_pipmass"]),
                       "expected_immune": float(gc.loc[c, "sum_pip"] * gc.loc["IMMUNE", "psc"]),
                       "sum_pip": float(gc.loc[c, "sum_pip"])}

# ratios
rr = {}
for _, x in R.iterrows():
    rr[f"{x.num}_{x.den}"] = {"ratio": float(x.ratio), "lo": float(x.lo), "hi": float(x.hi), "fold": float(x.fold),
                              "fold_lo": float(1 / x.hi), "fold_hi": float(1 / x.lo), "p_boot_ge1": float(x.p_boot_ge1)}
N["ratios"] = rr
for c in FOCUS:
    x = R[R.num == c]
    N["ratios"][f"{c}_fold_min"] = float(x.fold.min())
    N["ratios"][f"{c}_fold_max"] = float(x.fold.max())
N["ratios"]["n_ci_below_1"] = int((R.hi < 1).sum())
N["ratios"]["n_ratios"] = len(R)

# FinnGen
fg50 = fg[fg.n_sets >= 50].sort_values("psc")
N["finngen"] = {c: {"psc": f(fg.loc[c, "psc"]), "lo": f(fg.loc[c, "psc_lo"]), "hi": f(fg.loc[c, "psc_hi"]),
                    "n_sets": int(fg.loc[c, "n_sets"]), "n_loci": int(fg.loc[c, "n_loci"])}
                for c in FOCUS + COMPARATORS if c in fg.index}
N["finngen"]["n_classes_50"] = len(fg50)
N["finngen"]["AD_rank_50"] = int((fg50.psc < fg.loc["AD", "psc"]).sum() + 1)
N["finngen"]["below_AD_50"] = {c: float(fg50.loc[c, "psc"]) for c in fg50.index if fg50.loc[c, "psc"] < fg.loc["AD", "psc"]}
N["finngen"]["below_AD_50_n_sets"] = {c: int(fg50.loc[c, "n_sets"]) for c in N["finngen"]["below_AD_50"]}

# strata
st = {}
for (s, lev), x in S.groupby(["stratum", "level"]):
    key = s if lev == "all" else f"{s}: {lev}"
    x = x.set_index("cls")
    d = {c: {"psc": f(x.loc[c, "psc"]), "lo": f(x.loc[c, "lo"]), "hi": f(x.loc[c, "hi"]),
             "n_sets": f(x.loc[c, "n_sets"]), "sum_pip": f(x.loc[c, "sum_pip"])}
         for c in FOCUS + COMPARATORS if c in x.index}
    cp = x.loc[[c for c in COMPARATORS if c in x.index], "psc"]
    d["comp_min"], d["comp_max"] = float(cp.min()), float(cp.max())
    for c in FOCUS:
        if c in x.index and x.loc[c, "psc"] > 0:
            d[f"{c}_fold_min"] = float(cp.min() / x.loc[c, "psc"])
            d[f"{c}_fold_max"] = float(cp.max() / x.loc[c, "psc"])
    st[key] = d
N["strata"] = st
top = S[S.stratum == "top variant per set"].set_index("cls")
N["comparators"]["top_min"] = float(top.loc[COMPARATORS, "psc"].min())
N["comparators"]["top_max"] = float(top.loc[COMPARATORS, "psc"].max())
N["top_variant"] = {c: {"frac": float(top.loc[c, "psc"]), "n_psc": int(round(top.loc[c, "sum_pip"])),
                        "n_sets": int(top.loc[c, "n_sets"])} for c in FOCUS + COMPARATORS}

# AD subgroups
N["ad_subgroups"] = {k: {"psc": float(x.psc), "lo": f(x.lo), "hi": f(x.hi), "n_sets": int(x.n_sets),
                         "n_studies": int(x.n_studies), "n_loci": int(x.n_loci),
                         "n_sets_lt50k": int(x.n_sets_lt50k), "psc_lt50k": f(x.psc_lt50k)} for k, x in A.iterrows()}
N["ad_subgroups"]["n_sets_lt50k_all"] = int(A.n_sets_lt50k.sum())

# method check
N["pip_control"] = {"all_mean_diff": float(P.loc["ALL", "mean_diff"]), "all_frac_positive": float(P.loc["ALL", "frac_positive"]),
                    "all_n_sets": int(P.loc["ALL", "n_sets"]),
                    "n_classes_positive": int((P.drop(index="ALL").mean_diff > 0).sum()),
                    "n_classes": int(len(P) - 1),
                    "AD_mean_diff": float(P.loc["AD", "mean_diff"]), "PD_mean_diff": float(P.loc["PD", "mean_diff"])}

out = HERE / "numbers.json"
out.write_text(json.dumps(N, indent=1, sort_keys=True, allow_nan=False) + "\n")
print(f"wrote {out}")

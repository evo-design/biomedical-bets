"""Collect every number shown on the page into numbers.json (from results/)."""
import json

import pandas as pd
from scipy import stats

from common import (HERE, MIN_BULK_SAMPLES, MIN_CELLS_ORGAN, MIN_CELLS_STRATUM, MIN_CPM, MIN_GTEX_SAMPLES, MIN_MICE,
                    PSEUDO_CPM, RES, S0_FRACTION, WITHIN_THRESHOLD)

r2 = lambda x: round(float(x), 2)  # noqa: E731
r3 = lambda x: round(float(x), 3)  # noqa: E731


def summ(df, contrast, col):
    v = df[df.contrast == contrast][col].dropna()
    return {"n": int(len(v)), "median": r3(v.median()), "median2": r2(v.median()), "neg": int((v < 0).sum()),
            "pos": int((v > 0).sum())}


tms = {}
for lab in ("ss2", "10x"):
    o = pd.read_csv(RES / f"tms_{lab}_organs.tsv", sep="\t")
    s = pd.read_csv(RES / f"tms_{lab}_strata.tsv", sep="\t")
    q = pd.read_csv(RES / f"tms_{lab}_qc.tsv", sep="\t").set_index("age")
    d = {"pooled": {c: summ(o, c, "pooled_rho") for c in sorted(set(o.contrast))},
         "donor": {c: summ(o, c, "donor_rho") for c in sorted(set(o.contrast))},
         "strata": {c: summ(s, c, "pooled_rho") for c in sorted(set(s.contrast))},
         "qc": {int(a): {"cells": int(r.cells), "mice": int(r.mice), "median_counts": int(round(r.median_counts)),
                         "median_genes": int(round(r.median_genes)), "female_mice": int(r.female_mice),
                         "male_mice": int(r.male_mice)} for a, r in q.iterrows()},
         "meta": json.load(open(RES / f"tms_{lab}_meta.json"))}
    p = o[o.contrast == "24v3"].set_index("organ").pooled_rho.to_frame("a").join(
        o[o.contrast == "24v18"].set_index("organ").pooled_rho.to_frame("b"), how="inner").dropna()
    d["paired_24v3_24v18"] = {"organs": int(len(p)), "within_wave_higher": int((p.b > p.a).sum()),
                              "wilcoxon_p": float(stats.wilcoxon(p.a, p.b).pvalue)}
    tms[lab] = d
bulk = json.load(open(RES / "bulk_summary.json"))
bo = pd.read_csv(RES / "bulk_organs.tsv", sep="\t").set_index("tissue")
bulk_n = {k: (v if not isinstance(v, dict) else {**v, "median": r3(v["median"]), "median2": r2(v["median"])})
          for k, v in bulk.items()}
bulk_n["brain_24v3"] = r2(bo.loc["Brain", "24v3"])
bulk_n["brain_lin"] = r2(bo.loc["Brain", "lin_3to27"])
bulk_n["n_organs_analyzed"] = int(bo.lin_3to27.notna().sum())
bulk_n["n_samples_analyzed"] = int(bo.n.sum())
o2 = pd.read_csv(RES / "tms_ss2_organs.tsv", sep="\t")
w = o2[o2.contrast == "24v18"].pooled_rho.dropna()
tms["ss2"]["within_below_m0_2"] = int((w < WITHIN_THRESHOLD).sum())  # organs below the within_threshold parameter
tms["ss2"]["brain"] = {c: r3(o2[(o2.contrast == c) & (o2.organ == "brain")].pooled_rho.iloc[0]) for c in ("18v3", "24v3", "24v18")}
o10 = pd.read_csv(RES / "tms_10x_organs.tsv", sep="\t")
olds = [r3(o10[o10.contrast == c].pooled_rho.median()) for c in ("18v1", "21v1", "24v1", "30v1")]
tms["10x"]["old_v1_range"] = {"min": min(olds), "max": max(olds)}
gt = json.load(open(RES / "gtex_summary.json"))
gtex = {m: {"nonbrain_pos": gt[m]["nonbrain_pos"], "nonbrain_n": gt[m]["nonbrain_n"],
            "nonbrain_median": r2(gt[m]["nonbrain_median"]), "brain_neg": gt[m]["brain_neg"], "brain_n": gt[m]["brain_n"],
            "brain_median": r2(gt[m]["brain_median"])} for m in ("M1", "M2")}
gtt = pd.read_csv(RES / "gtex_tissues.tsv", sep="\t")
for m in ("M1", "M2"):
    gtex[m]["nonbrain_neg"] = int((gtt[~gtt.brain][m] < 0).sum())
gtex["tissues"] = gt["tissues"]
N = {"tms": tms, "bulk": bulk_n, "gtex": gtex,
     "params": {"min_cpm_ss2": MIN_CPM["ss2"], "min_cpm_10x": MIN_CPM["10x"], "min_cells_organ": MIN_CELLS_ORGAN,
                "min_cells_stratum": MIN_CELLS_STRATUM, "min_mice": MIN_MICE, "min_gtex_samples": MIN_GTEX_SAMPLES,
                "min_bulk_samples": MIN_BULK_SAMPLES, "within_threshold": WITHIN_THRESHOLD, "pseudocount_cpm": PSEUDO_CPM,
                "s0_fraction": S0_FRACTION, "ages_months": [1, 3, 18, 21, 24, 27, 30]},
     "ratio_ss2_18v3_24v3": r2(tms["ss2"]["pooled"]["18v3"]["median"] / tms["ss2"]["pooled"]["24v3"]["median"])}
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True)[:6000])

"""Collect every number shown on the page into analysis/oskm-clock-polarity/numbers.json (reads results/ only)."""
import json

import numpy as np
import pandas as pd

from scipy import stats

from common import HERE, N_CLOCK, RES, T_CUT

out = {"parameters": {"t_cut": T_CUT, "n_clock_cpgs": N_CLOCK, "cv_folds": 5, "beta_bin_width": 0.02,
                      "background_abs_t_max": 1, "dermis_top_n": 2000}}
ref = json.load(open(RES / "reference_summary.json"))
out["reference"] = ref
m = pd.read_csv(RES / "gill_samples.tsv", sep="\t", index_col=0, dtype={"donor": str, "exp": str})
out["design"] = {"n_arrays": int(len(m)), "n_donors": int(m.donor.nunique()),
                 "donor_ages": sorted(int(a) for a in m.dropna(subset=["donor"]).drop_duplicates("donor").donor_age),
                 "days": sorted(int(d) for d in m[m.grp == "OFF"].day.unique()),
                 "n_by_group": {g: int(n) for g, n in m.grp.value_counts().items()},
                 "n_off_by_day": {str(d): int(n) for d, n in m[m.grp == "OFF"].day.value_counts().sort_index().items()},
                 "n_day17_donors": int(m[(m.grp == "OFF") & (m.day == 17)].donor.nunique())}

cv = pd.read_csv(RES / "clock_cv.tsv", sep="\t").set_index("clock")
out["clocks"] = {c: {k: float(cv.at[c, k]) for k in ("cv_r", "cv_mae", "alpha", "min_abs_t")} for c in cv.index}

S = pd.read_csv(RES / "clock_delta_summary.tsv", sep="\t")
out["clock_deltas"] = {}
for r in S.itertuples():
    key = f"{r.scheme} | {r.grp} | day {r.day}"
    out["clock_deltas"][key] = {"n": int(r.n), "hyper_mean": r.hyper_mean, "hypo_mean": r.hypo_mean,
                                "hyper_npos": int(r.hyper_npos), "hypo_npos": int(r.hypo_npos),
                                "hyper_p": None if pd.isna(r.hyper_p) else r.hyper_p,
                                "hypo_p": None if pd.isna(r.hypo_p) else r.hypo_p}
cd = pd.read_csv(RES / "clock_deltas.tsv", sep="\t")
d17 = cd[(cd.scheme == "donor") & (cd.grp == "OFF") & (cd.day == 17)]
out["day17_per_sample"] = {r.sample: {"d_hypo": r.d_hypo, "d_hyper": r.d_hyper} for r in d17.itertuples()}
out["day17_hypo_range"] = {"min": float(d17.d_hypo.min()), "max": float(d17.d_hypo.max())}
# one donor contributes two day-17 arrays (separate experiments, same pooled controls): average them, test across donors
dm = d17.groupby("donor").d_hypo.mean()
tt = stats.ttest_1samp(dm, 0)
out["day17_hypo_donor_level"] = {"n_donors": int(len(dm)), "min": float(dm.min()), "max": float(dm.max()),
                                 "mean": float(dm.mean()), "t": float(tt.statistic), "p": float(tt.pvalue)}

sh = pd.read_csv(RES / "methylation_shift.tsv", sep="\t")
off = sh[(sh.grp == "OFF") & (sh.scheme == "donor")]
out["methylation_shift_off_donor"] = {
    "n": int(len(off)), "n_hyper_loses": int((off.median_change_age_hyper < 0).sum()),
    "n_hypo_loses": int((off.median_change_age_hypo < 0).sum()),
    "n_both_lose": int(((off.median_change_age_hyper < 0) & (off.median_change_age_hypo < 0)).sum()),
    "n_global_mean_negative": int((off.mean_change_all < 0).sum()),
    "n_global_median_positive": int((off.median_change_all > 0).sum()),
    "day17_mean_change_all": float(off[off.day == 17].mean_change_all.mean()),
}

bs = pd.read_csv(RES / "background_sets.tsv", sep="\t").iloc[0]
out["background_sets"] = {k: (float(v) if isinstance(v, float) and not float(v).is_integer() else int(v))
                          for k, v in bs.items()}
B = pd.read_csv(RES / "background_summary.tsv", sep="\t")
out["background"] = {}
for r in B.to_dict("records"):
    key = f"{r['group']} | {r['subset']}"
    out["background"][key] = {k: (None if isinstance(v, float) and np.isnan(v) else v)
                              for k, v in r.items() if k not in ("group", "subset")}
d17b = B[(B.group == "transient") & (B.subset == "day17")].iloc[0]
out["background_derived"] = {
    "hannum_hypo_fraction_remaining_day17": float(d17b.hannum_hypo_corrected_mean / d17b.hannum_hypo_raw_mean),
    "hannum_hypo_n_negative_corrected_day17": int(d17b.n - d17b.hannum_hypo_corrected_npos),
    "hannum_hypo_n_negative_raw_day17": int(d17b.n - d17b.hannum_hypo_raw_npos),
}
pp = pd.read_csv(RES / "background_per_pair.tsv", sep="\t")
out["background_per_pair_day17"] = {r.array: {"background": r.background_mean_change,
                                              "hannum_hypo_raw": r.hannum_hypo_raw,
                                              "hannum_hypo_corrected": r.hannum_hypo_corrected}
                                    for r in pp[(pp.group == "transient") & (pp.day == 17)].itertuples()}
# the 13 released and 21 failed pairs come from three donors: average each corrected score within donor and test the
# donor means (one-sample t test), since the exact sign-flip tests over pairs treat a donor's arrays as independent
out["background_donor_level"] = {}
for grp in ("transient", "failed"):
    sub = pp[pp.group == grp]
    g = {"pairs_per_donor": {k: int(v) for k, v in sub.donor.value_counts().sort_index().items()}}
    for k in ("hannum_hyper", "hannum_hypo", "dermis_hyper", "dermis_hypo"):
        dmn = sub.groupby("donor")[f"{k}_corrected"].mean()
        g[f"{k}_corrected"] = {"donor_means": {d: float(v) for d, v in dmn.items()},
                               "n_donors_pos": int((dmn > 0).sum()), "p": float(stats.ttest_1samp(dmn, 0).pvalue)}
    out["background_donor_level"][grp] = g
json.dump(out, open(HERE / "numbers.json", "w"), indent=1)
print(json.dumps({k: out[k] for k in ("reference", "design", "clocks", "methylation_shift_off_donor",
                                      "background_derived")}, indent=1))

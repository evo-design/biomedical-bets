#!/usr/bin/env python3
"""Merge results/n01.json (bulk) and results/n02.json (single cell) into analysis/pouch-sulfate-transporter/numbers.json
and add the derived values quoted in the web text (fold changes, percentages, per-group counts). No raw data are read."""
from common import *

B = json.load(open(RES / "n01.json"))
S = json.load(open(RES / "n02.json"))
pairs = pd.read_csv(RES / "gse65270_pairs.tsv", sep="\t")
sc = pd.read_csv(RES / "sc_donors.tsv", sep="\t")
X = {}

g = B["gse65270"]
ni, inf = g["noninflamed"], g["inflamed"]
# share of the prepouch level remaining, from the mean log2 change
X["noninflamed_pct_remaining"] = {q: 100 * 2 ** ni[q]["mean"] for q in ["SLC13A1", "SLC10A2", "FABP6"]}
X["noninflamed_fold_loss"] = {q: 2 ** -ni[q]["mean"] for q in ["SLC13A1", "SLC10A2"]}
X["all_fold_loss_SLC13A1"] = 2 ** -g["all"]["SLC13A1"]["mean"]
X["gse81266_UC_fold_loss_SLC13A1"] = 2 ** -B["gse81266"]["UC"]["SLC13A1"]["mean"]
X["gse81266_UC_pct_remaining"] = {q: 100 * 2 ** B["gse81266"]["UC"][q]["mean"] for q in ["SLC13A1", "SLC10A2"]}
# fraction of healthy ileum-minus-colon range lost, as percentages
X["p1_pct"] = {s: {q: 100 * B["p1"][s][f"frac_{q}"] for q in ["SLC13A1", "SLC10A2", "FABP6"]} for s in B["p1"]}
X["p1_ratio"] = {s: B["p1"][s]["ratio"] for s in B["p1"]}
X["p1_threshold"] = 1.5
# paired bootstrap of the ratio over people (10,000 draws; the ileum-to-colon differences held fixed). The interval
# is taken for SLC10A2/SLC13A1, which stays finite because SLC13A1 always falls, and inverted; when SLC10A2's resampled
# mean change reaches zero the ratio has no upper bound, recorded as None.
rng_ic = B["range_ileum_minus_colon"]
boot = np.random.default_rng(2026)
X["p1_ratio_boot"] = {}
for s, dd in [("all", pairs), ("noninflamed", pairs[pairs.diagnosis.isin(NONINFLAMED)]),
              ("inflamed", pairs[pairs.diagnosis.isin(INFLAMED)])]:
    a, b = dd.d_SLC13A1.to_numpy(), dd.d_SLC10A2.to_numpy()
    idx = boot.integers(0, len(dd), (10000, len(dd)))
    fa, fb = -a[idx].mean(axis=1) / rng_ic["SLC13A1"], -b[idx].mean(axis=1) / rng_ic["SLC10A2"]
    if (fa <= 0).any():
        raise ValueError(f"SLC13A1 did not fall in some resamples of {s}")
    lo_inv, hi_inv = np.percentile(fb / fa, [2.5, 97.5])
    X["p1_ratio_boot"][s] = {"n_draws": 10000, "lo": float(1 / hi_inv), "hi": (float(1 / lo_inv) if lo_inv > 0 else None),
                             "share_ge_threshold": float((fb / fa <= 1 / 1.5).mean()),
                             "share_SLC10A2_not_falling": float((fb <= 0).mean())}
X["resid_percentile_all_pct"] = 100 * B["ileum_enriched"]["resid_pct_all_SLC13A1"]
X["background_gap_log2"] = B["background"]["SLC13A1_median_ileum"] - B["background"]["unannotated_median_ileum"]
X["SLC13A1_ileum_percentile_pct"] = 100 * B["background"]["SLC13A1_ileum_percentile_among_genes"]
# SLC13A1 alone fell, SLC10A2 rose or held (change > -0.5) in non-inflamed pairs
nip = pairs[pairs.diagnosis.isin(NONINFLAMED)]
X["noninflamed_SLC13A1_down_SLC10A2_held"] = int(((nip.d_SLC13A1 < 0) & (nip.d_SLC10A2 > -0.5)).sum())
X["noninflamed_SLC13A1_more_than_1log2"] = int((nip.d_SLC13A1 < -1).sum())
X["noninflamed_SLC10A2_more_than_1log2"] = int((nip.d_SLC10A2 < -1).sum())
X["n_noninflamed"] = len(nip)
# same-batch subset composition
X["same_batch_CDL"] = B["gse65270_paired"]["same_batch_by_dx"].get("CDL", 0)
X["same_batch_inflamed"] = sum(B["gse65270_paired"]["same_batch_by_dx"].get(k, 0) for k in INFLAMED)

# single cell, main filter (absorptive epithelial cells, at least 100 per sample)
main = sc[(sc["filter"] == "absorptive_epithelial") & sc.enough_cells]
for study in ["GSE242086", "GSE246987"]:
    d = main[main.study == study]
    r = {"n": len(d), "rel_down": int((d.rel < 0).sum()), "rel_up": int((d.rel > 0).sum()), "rel_tie": int((d.rel == 0).sum()),
         "rel_median": float(d.rel.median()), "SLC13A1_down": int((d.d_SLC13A1 < 0).sum()),
         "SLC10A2_down": int((d.d_SLC10A2 < 0).sum()),
         "SLC13A1_pct_remaining_median": float(100 * (2 ** d.d_SLC13A1).median()),
         "SLC10A2_pct_remaining_median": float(100 * (2 ** d.d_SLC10A2).median()),
         "cells_min": int(min(d.cells_pouch.min(), d.cells_ileum.min())),
         "cells_median": float(pd.concat([d.cells_pouch, d.cells_ileum]).median())}
    for grp, dg in d.groupby("group"):
        r[grp] = {"n": len(dg), "rel_down": int((dg.rel < 0).sum()), "rel_up": int((dg.rel > 0).sum()),
                  "rel_tie": int((dg.rel == 0).sum()), "rel_median": float(dg.rel.median())}
    X[f"sc_{study}"] = r
sc242 = main[main.study == "GSE242086"]
X["sc_GSE242086_min_rel"] = float(sc242.rel.min())
X["sc_GSE242086_zero_pouch_SLC13A1"] = int((sc242.counts_SLC13A1_pouch == 0).sum())
X["sc_GSE242086_SLC13A1_counts_ileum_range"] = [int(sc242.counts_SLC13A1_ileum.min()), int(sc242.counts_SLC13A1_ileum.max())]
cdp1 = main[(main.study == "GSE246987") & (main.donor == "cdp_1")].iloc[0]
X["sc_cdp_1"] = {k: (float(cdp1[k]) if not isinstance(cdp1[k], str) else cdp1[k])
                 for k in ["rel", "counts_SLC13A1_pouch", "counts_SLC13A1_ileum", "counts_SLC10A2_pouch", "counts_SLC10A2_ileum"]}
cdp6 = main[(main.study == "GSE246987") & (main.donor == "cdp_6")].iloc[0]
X["sc_cdp_6_counts"] = [int(cdp6.counts_SLC13A1_pouch), int(cdp6.counts_SLC13A1_ileum),
                        int(cdp6.counts_SLC10A2_pouch), int(cdp6.counts_SLC10A2_ileum)]
# donor OR109: both genes nearly absent from pouch absorptive cells, so its relative change rests on a few counts, its size on the
# pseudocount, and its sign differs between the absorptive-epithelial filter and all cells
or109 = sc[(sc.study == "GSE242086") & (sc.donor == "OR109")].set_index("filter")
X["sc_OR109"] = {f: {k: float(or109.at[f, k]) for k in ["rel", "counts_SLC13A1_pouch", "counts_SLC13A1_ileum",
                                                         "counts_SLC10A2_pouch", "counts_SLC10A2_ileum"]}
                 for f in ["absorptive_epithelial", "all"]}
ctrl2 = sc[(sc["filter"] == "absorptive_epithelial") & (sc.study == "GSE246987") & (sc.donor == "ctrl_2")].iloc[0]
X["sc_ctrl_2_cells"] = [int(ctrl2.cells_pouch), int(ctrl2.cells_ileum)]
ctrl5 = main[(main.study == "GSE246987") & (main.donor == "ctrl_5")].iloc[0]
X["sc_ctrl_5_rel"] = float(ctrl5.rel)

N = {"bulk": B, "singlecell": S, "derived": X}
dump(N, HERE / "numbers.json")
print(json.dumps(clean(X), indent=1)[:4000])

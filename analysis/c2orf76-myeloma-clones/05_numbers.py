"""Collect every number shown on the page into numbers.json (rounded in code), from results/ only.

    python 05_numbers.py
"""
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import A, RES, COHORTS, TARGET


def r(x, d=2):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), d)


def wm(cohort, gene=TARGET, ref="HK", subset="all", min_cells=5):
    d = pd.read_csv(RES / f"{cohort}_withinmarrow.tsv", sep="\t")
    row = d[(d.gene == gene) & (d.ref == ref) & (d.subset == subset) & (d.min_cells == min_cells)]
    assert len(row) == 1, (cohort, gene, ref, subset)
    x = row.iloc[0]
    return {"n": int(x.n_marrows), "higher": int(x.clone_higher), "lower": int(x.clone_lower), "rr": r(x.rate_ratio),
            "lo": r(x.boot_lo), "hi": r(x.boot_hi), "sign_p2": r(x.sign_p2, 4), "score_p1": float(x.score_p1),
            "expected_normal_umi": r(x.expected_normal_umi, 0), "observed_normal_umi": r(x.observed_normal_umi, 0)}


N = {}
calls = pd.read_csv(RES / "GSE293872_clone_calls.tsv", sep="\t")
healthy = calls[calls.status == "healthy"]
called = calls[calls.status == "clone called"]
N["gse293872_calls"] = {
    "healthy_top_pair_share_min_pct": r(100 * healthy.top_pair_share.min(), 0),
    "healthy_top_pair_share_max_pct": r(100 * healthy.top_pair_share.max(), 0),
    "patients": int((calls.stage != "HA").sum()), "patients_called": len(called),
    "excluded_share_pct": r(100 * calls.loc[calls.status.str.startswith("excluded"), "top_pair_share"].iloc[0], 1),
    "n_healthy": len(healthy), "n_mm_called": int((called.stage == "MM").sum()), "n_al_called": int((called.stage == "AL").sum())}

per = {}
for c in COHORTS:
    per[c] = {"hk": wm(c), "nonig": wm(c, ref="nonIG")}
    subsets = ["precursor", "MM"] if c != "GSE293872" else ["MM", "AL"]
    for s in subsets:
        per[c][f"hk_{s}"] = wm(c, subset=s)
    per[c]["controls"] = {g: wm(c, gene=g) for g in ["CD27", "CD19", "CD81", "KIT", "CCND1"]}
    per[c]["gapdh_nonig"] = wm(c, gene="GAPDH", ref="nonIG")
per["GSE293872_opposite_isotype"] = {"hk": wm("GSE293872_opposite_isotype")}
N["within_marrow"] = per
hk = [per[c]["hk"] for c in COHORTS]
N["combined"] = {"marrows": sum(h["n"] for h in hk), "higher": sum(h["higher"] for h in hk),
                 "lower": sum(h["lower"] for h in hk),
                 "precursor_marrows": per["GSE193531"]["hk_precursor"]["n"] + per["GSE232988"]["hk_precursor"]["n"],
                 "precursor_higher": per["GSE193531"]["hk_precursor"]["higher"] + per["GSE232988"]["hk_precursor"]["higher"],
                 "cohorts": len(COHORTS)}
h, n = N["combined"]["higher"], N["combined"]["higher"] + N["combined"]["lower"]
N["combined"]["sign_p2"] = float(stats.binomtest(h, n, 0.5).pvalue)
hp, npc = N["combined"]["precursor_higher"], N["combined"]["precursor_marrows"]
N["combined"]["precursor_sign_p2"] = r(stats.binomtest(hp, npc, 0.5).pvalue, 3)
N["combined"]["rr_min"] = min(h_["rr"] for h_ in hk)
N["combined"]["rr_max"] = max(h_["rr"] for h_ in hk)
N["controls_range"] = {g: {"min": min(per[c]["controls"][g]["rr"] for c in COHORTS),
                           "max": max(per[c]["controls"][g]["rr"] for c in COHORTS)} for g in ["CD27", "CD19", "KIT"]}
N["controls_cd27_lower"] = {c: per[c]["controls"]["CD27"]["lower"] for c in COHORTS}

# cells behind the pairs
cells = {}
for c in COHORTS:
    p = pd.read_csv(RES / f"{c}_pairs.tsv", sep="\t")
    cells[c] = {"clone_cells": int(p.clone_cells.sum()), "normal_cells": int(p.normal_cells.sum()),
                "stages": p.stage.value_counts().to_dict()}
N["pair_cells"] = cells
N["pair_cells_total"] = {"clone": sum(v["clone_cells"] for v in cells.values()),
                         "normal": sum(v["normal_cells"] for v in cells.values())}

g = pd.read_csv(RES / "genome_summary.tsv", sep="\t").set_index("cohort")
N["genome"] = {c: {"band_pct": r(100 * g.loc[c, "frac_band_ge"], 1), "n_band": int(g.loc[c, "n_band"]),
                   "all_pct": r(100 * g.loc[c, "frac_eligible_ge"], 1), "n_eligible": int(g.loc[c, "n_eligible"])} for c in COHORTS}
j = pd.read_csv(RES / "genome_joint.tsv", sep="\t").set_index("set")
N["genome_joint"] = {"all_n": int(j.loc["all eligible", "n_genes"]), "all_other": int(j.loc["all eligible", "n_other_ge_all"]),
                     "all_pct": r(100 * j.loc["all eligible", "n_other_ge_all"] / (j.loc["all eligible", "n_genes"] - 1), 2),
                     "band_n": int(j.loc["abundance matched", "n_genes"]), "band_other": int(j.loc["abundance matched", "n_other_ge_all"])}

cn = pd.concat([pd.read_csv(RES / f"{c}_cnv.tsv", sep="\t") for c in COHORTS])
N["cnv"] = {"pairs": len(cn), "target_above_window": int((cn.target_minus_window > 0).sum()),
            "window_gain": int((cn.window_lr >= 0.15).sum()),
            "calibration_pct": {c: r(100 * np.mean((d.arm1q >= .15) | (d.arm13q <= -.15)), 0) for c, d in cn.groupby("cohort")},
            "median_window": r(cn.window_lr.median(), 2), "median_excess": r(cn.target_minus_window.median(), 2)}
# marrows whose normal cells have no C2orf76 UMI (their target ratio rests on the +1 pseudocount), and the rest
pz = pd.concat([pd.read_csv(RES / f"{c}_pairs.tsv", sep="\t") for c in COHORTS])[["cohort", "donor", "normal_target"]]
cz = cn.merge(pz, on=["cohort", "donor"], how="left", validate="one_to_one")
if cz.normal_target.isna().any():
    raise ValueError("CNV marrows missing from the pairs tables")
nz = cz[cz.normal_target > 0]
N["cnv"]["zero_normal"] = int((cz.normal_target == 0).sum())
N["cnv"]["nonzero_pairs"] = len(nz)
N["cnv"]["nonzero_above_window"] = int((nz.target_minus_window > 0).sum())
N["cnv"]["calibration_min_pct"] = min(N["cnv"]["calibration_pct"].values())
N["cnv"]["calibration_max_pct"] = max(N["cnv"]["calibration_pct"].values())

glm = pd.concat([pd.read_csv(RES / f"{c}_glm.tsv", sep="\t") for c in COHORTS])
N["glm"] = {f"{x.cohort}_{x.model}": {"rr": r(x.clone_rate_ratio), "lo": r(x.lo), "hi": r(x.hi), "n_cells": int(x.n_cells)}
            for x in glm.itertuples()}
adj = glm[glm.model == "adjusted"].clone_rate_ratio
N["glm_adjusted_min"], N["glm_adjusted_max"] = r(adj.min()), r(adj.max())
# requiring at least 10 clonal and 10 normal cells per marrow
N["min10"] = {c: wm(c, min_cells=10) for c in COHORTS}
N["min10_total"] = {"n": sum(v["n"] for v in N["min10"].values()),
                    "higher": sum(v["higher"] for v in N["min10"].values())}
# marker-negative stratum by cohort
N["strata_marker_negative"] = {}
for c in COHORTS:
    st = pd.read_csv(RES / f"{c}_strata.tsv", sep="\t").set_index("stratum").loc["marker_negative"]
    N["strata_marker_negative"][c] = {"n": int(st.n_marrows), "higher": int(st.higher), "lower": int(st.lower)}
sp = pd.read_csv(RES / "strata_pooled.tsv", sep="\t").set_index("stratum")
N["strata_pooled"] = {s: {"n": int(x.n_marrows), "higher": int(x.higher), "lower": int(x.lower), "rr": r(x.hk_rate_ratio),
                          "lo": r(x.boot_lo), "hi": r(x.boot_hi)} for s, x in sp.iterrows()}

au = pd.concat([pd.read_csv(RES / f"{c}_auc.tsv", sep="\t") for c in COHORTS])
N["per_cell_auc"] = {c: {"n": len(d), "c2orf76": r(d.auc_C2orf76.median()), "pool20_c2orf76": r(d.pool20_C2orf76.median()),
                         "cd27": r(d.auc_CD27.median()), "pool20_cd27": r(d.pool20_CD27.median(), 3),
                         "pool20_cd19": r(d.pool20_CD19.median(), 3)} for c, d in au.groupby("cohort")}
N["per_cell_auc_c2orf76_min"] = min(v["c2orf76"] for v in N["per_cell_auc"].values())
N["per_cell_auc_c2orf76_max"] = max(v["c2orf76"] for v in N["per_cell_auc"].values())
det = pd.read_csv(RES / "detection.tsv", sep="\t")
N["detection_pct"] = {f"{x.cohort}_{x.state}": r(100 * x.detected_fraction, 0) for x in det.itertuples()}
dc, dn = det[det.state == "clone"].detected_fraction * 100, det[det.state == "normal"].detected_fraction * 100
N["detection_range_pct"] = {"clone_min": r(dc.min(), 0), "clone_max": r(dc.max(), 0), "normal_min": r(dn.min(), 0), "normal_max": r(dn.max(), 0)}

nv = pd.read_csv(RES / "normal_vs_healthy.tsv", sep="\t")
N["normal_vs_healthy"] = {}
from common import auc  # noqa: E402
for c, d in nv.groupby("cohort"):
    x, y = d.ratio[d.group == "patient"], d.ratio[d.group == "healthy"]
    N["normal_vs_healthy"][c] = {"n_patients": len(x), "n_healthy": len(y), "auc": r(auc(x, y)),
                                 "mwu_p2": r(stats.mannwhitneyu(x, y, alternative="two-sided").pvalue)}

b_all = pd.read_csv(RES / "gse175384_tests.tsv", sep="\t")
b = b_all[b_all.measure == "c2orf76_hk"].set_index(["group_a", "group_b"])
bulk = {}
for key, (ga, gb) in {"clonal_vs_mature": ("clonal MGUS + myeloma", "normal stages 4-5"),
                      "mgus_vs_mature": ("clonal MGUS", "normal stages 4-5"),
                      "mm_vs_mature": ("clonal myeloma", "normal stages 4-5"),
                      "al_vs_mature": ("clonal AL", "normal stages 4-5"),
                      "mature_vs_immature": ("normal stages 4-5", "normal stages 1-2"),
                      "marrow_vs_plasmablast": ("normal marrow (all stages)", "blood plasmablasts")}.items():
    x = b.loc[(ga, gb)]
    bulk[key] = {"fold": r(x.fold_mean), "auc": r(x.auc_a_gt_b), "p1": r(x.p1, 3), "n_a": int(x.n_a), "n_b": int(x.n_b)}
N["sorted_bulk"] = bulk
# the same main contrast with C2orf76 as counts per million non-immunoglobulin counts instead of per housekeeping counts
x = b_all[b_all.measure == "c2orf76_cpm"].set_index(["group_a", "group_b"]).loc[("clonal MGUS + myeloma", "normal stages 4-5")]
N["sorted_bulk_cpm"] = {"clonal_vs_mature": {"fold": r(x.fold_mean), "auc": r(x.auc_a_gt_b), "p1": r(x.p1, 3)}}
sm = pd.read_csv(RES / "gse175384_samples.tsv", sep="\t")
# medians per 1,000 housekeeping counts: clones (MGUS + myeloma) and the CD56+ stage 5 normal cells alone
N["sorted_bulk_medians"] = {"clonal": r(1000 * sm.c2orf76_hk[sm.group.isin(["MGUS_CPP", "MM_CPP"])].median(), 1),
                            "stage5": r(1000 * sm.c2orf76_hk[sm.stage == 5].median(), 1),
                            "n_stage5": int((sm.stage == 5).sum()), "n_stage4": int((sm.stage == 4).sum())}
N["sorted_bulk_counts"] = {"mgus": int((sm.group == "MGUS_CPP").sum()), "mm": int((sm.group == "MM_CPP").sum()),
                           "al": int((sm.group == "AL_CPP").sum()), "normal_marrow": int(sm.stage.notna().sum()),
                           "plasmablasts": int(sm.group.str.startswith("HA_Plasmablasts").sum())}

pr = pd.read_csv(RES / "pxd078279_stage.tsv", sep="\t").set_index("gene")
N["protein"] = {gname: {"detected": int(x.n_detected), "samples": int(x.n_samples), "rho": r(x.censored_spearman_rho),
                        "p2": r(x.p2, 2), "det_mgus_pct": r(100 * x.det_MGUS, 0), "det_smm_pct": r(100 * x.det_SMM, 0),
                        "det_ndmm_pct": r(100 * x.det_NDMM, 0)} for gname, x in pr.iterrows()}
pc = pd.read_csv(RES / "pxd078279_c2orf76.tsv", sep="\t")
N["protein_samples"] = pc.stage.value_counts().to_dict()

cs = pd.read_csv(RES / "cohort_summary.tsv", sep="\t")
N["cohort_cells"] = {c: {"plasma_cells": int(d.plasma_cells.sum()), "donors": int(d.groupby("stage").donors_in_stage.first().sum())}
                     for c, d in cs.groupby("cohort")}
gn = [per[c]["gapdh_nonig"]["rr"] for c in COHORTS]
N["gapdh_nonig_range"] = {"min": min(gn), "max": max(gn)}

json.dump(N, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N["combined"]), json.dumps(N["cnv"]))

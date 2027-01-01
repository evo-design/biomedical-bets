#!/usr/bin/env python3
"""Step 03: collect the values shown on the page into numbers.json (from results/)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
rd = lambda f: pd.read_csv(RES / f, sep="\t")
out = json.loads((RES / "numbers_02.json").read_text())
PORP, FERRET = "Phocoena_phocoena", "Mustela_putorius"

# main scans
m = rd("main_summary.tsv").set_index(["analysis", "feature"])
for tag in ("full", "no_porpoise", "no_NMR"):
    for fn in ("loss", "cn", "cn_zero_copies"):
        r = m.loc[(tag, fn)]
        k = f"{tag}_{fn}"
        out[f"{k}_ntest"] = int(r.ntest)
        out[f"{k}_frac_p05"] = float(r.frac_p05)
        out[f"{k}_frac_p05_pct"] = 100 * float(r.frac_p05)
        out[f"{k}_nq10"] = int(r.n_q10)
        out[f"{k}_n_p001"] = int(r.n_p001)
        out[f"{k}_frac_neg_p05_pct"] = 100 * float(r.frac_neg_p05)
        out[f"{k}_porp_minor_all_pct"] = 100 * float(r.porp_minor_all)
        out[f"{k}_n_porp_minor_p001"] = int(r.n_porp_minor_p001)
        if not np.isnan(r.porp_minor_p001):
            out[f"{k}_porp_minor_p001_pct"] = 100 * float(r.porp_minor_p001)
out["full_total_q10"] = out["full_loss_nq10"] + out["full_cn_nq10"]
out["full_total_q10_zero_copies"] = out["full_loss_nq10"] + out["full_cn_zero_copies_nq10"]
out["full_minus_noporp_loss_pts"] = out["full_loss_frac_p05_pct"] - out["no_porpoise_loss_frac_p05_pct"]
out["loss_tests_dropped_without_porpoise"] = out["full_loss_ntest"] - out["no_porpoise_loss_ntest"]
for k in ("decomp_porp_minor_frac_p05_full", "decomp_porp_minor_frac_p05_noporp",
          "decomp_porp_major_frac_p05_full", "decomp_porp_major_frac_p05_noporp"):
    out[k + "_pct"] = 100 * out[k]

lt = rd("loss_tests_full_vs_noporpoise.tsv").dropna(subset=["p_full"])
# loss tests that cannot be run without the porpoise: the minority class falls below 4 species, or (with 4 or more
# left) all remaining minority species belong to one order, as the porpoise is the only cetacean
_u = lt[lt.p_noporp.isna()]
assert len(_u) == out["n_loss_tests_untestable_without_porpoise"] and bool(_u.porp_minor.astype(bool).all())
out["n_untestable_without_porpoise_minor_lt4"] = int((_u.n_minor - 1 < 4).sum())
out["n_untestable_without_porpoise_one_order"] = int((_u.n_minor - 1 >= 4).sum())
for lab, c in (("p05", 0.05), ("p01", 0.01), ("p001", 0.001)):
    out[f"porp_minor_share_{lab}_pct"] = 100 * float(lt.porp_minor[lt.p_full < c].mean())
    out[f"n_loss_tests_{lab}"] = int((lt.p_full < c).sum())

# hits
h = rd("q10_hits_full.tsv")
out["hits_n_testable_without_porpoise"] = int(h.p_noporp.notna().sum())
out["hits_min_p_without_porpoise"] = float(h.p_noporp.min())
for _, r in h.iterrows():
    out[f"hit_{r.symbol}_{r.feature}_p_full"] = float(r.p)
    if not np.isnan(r.p_noporp):
        out[f"hit_{r.symbol}_{r.feature}_p_noporp"] = float(r.p_noporp)

st = rd("species_table.tsv")
out["n_cetacea_in_set"] = int((st.Orders == "Cetacea").sum())
out["porpoise_elogit"] = float(st.loc[st.sp == PORP, "Y"].iloc[0])
out["n_orders_in_set"] = int(st.Orders.nunique())

# residuals
sr = rd("species_residuals.tsv")
out["resid_porpoise"] = float(sr.loc[sr.sp == PORP, "stud_resid"].iloc[0])
nxt = sr[sr.sp != PORP].iloc[0]
out["resid_next_species"] = nxt.sp
out["resid_next"] = float(nxt.stud_resid)
out["resid_next_records"], out["resid_next_neoplasms"], out["resid_next_sources"] = int(nxt.n), int(nxt.k), int(nxt.sources)
out["n_species_zero_neoplasms"] = int((sr.k == 0).sum())
out["porpoise_L_calls"] = int(sr.loc[sr.sp == PORP, "n_L_calls"].iloc[0])
out["porpoise_L_calls_rank"] = int(sr.n_L_calls.rank(ascending=False, method="min")[sr.sp == PORP].iloc[0])

# leave one out (PGLS)
lo = rd("loso_pgls.tsv")
oth = lo[lo.dropped != PORP]
out["loso_n_drops"] = int(len(lo))
out["loso_porpoise_frac_p05_pct"] = 100 * float(lo.loc[lo.dropped == PORP, "loss_frac_p05"].iloc[0])
out["loso_next_species"] = oth.iloc[0].dropped
out["loso_next_frac_p05_pct"] = 100 * float(oth.loss_frac_p05.min())
out["loso_max_frac_p05_pct"] = 100 * float(oth.loss_frac_p05.max())
out["loso_median_other_frac_p05_pct"] = 100 * float(oth.loss_frac_p05.median())
out["loso_other_min_loss_nq10"] = int(oth.loss_nq10.min())
out["loso_other_max_loss_nq10"] = int(oth.loss_nq10.max())
out["loso_other_min_cn_nq10"] = int(oth.cn_nq10.min())
out["loso_other_max_cn_nq10"] = int(oth.cn_nq10.max())
out["loso_n_other_below_10pct"] = int((oth.loss_frac_p05 < 0.10).sum())
out["loso_ferret_loss_nq10"] = int(lo.loc[lo.dropped == FERRET, "loss_nq10"].iloc[0])

# null traits
nu = rd("bm_null.tsv").set_index("analysis")
for tag in ("full", "no_porpoise"):
    r = nu.loc[tag]
    out[f"null_{tag}_nsim"] = int(r.nsim)
    out[f"null_{tag}_mean_pct"] = 100 * float(r.null_mean)
    out[f"null_{tag}_p95_pct"] = 100 * float(r.null_p95)
    out[f"null_{tag}_p99_pct"] = 100 * float(r.null_p99)
    out[f"null_{tag}_max_pct"] = 100 * float(r.null_max)
    out[f"null_{tag}_n_ge_obs"] = int(r.n_ge_obs)
    out[f"null_{tag}_emp_p"] = float(r.emp_p)

# weights and other porpoise assemblies
w = rd("weights.tsv").set_index(["weights", "analysis"])
for wn in ("sqrt_n", "n", "none"):
    for tag in ("full", "no_porpoise"):
        out[f"w_{wn}_{tag}_frac_p05_pct"] = 100 * float(w.loc[(wn, tag), "frac_p05"])
        out[f"w_{wn}_{tag}_nq10"] = int(w.loc[(wn, tag), "n_q10"])
a = rd("porpoise_assemblies.tsv").set_index(["porpoise_assembly", "feature"])
for asm in ("HLphoPho1", "HLphoPho2", "HLphoPho3"):
    out[f"asm_{asm}_loss_frac_p05_pct"] = 100 * float(a.loc[(asm, "loss"), "frac_p05"])
    out[f"asm_{asm}_loss_nq10"] = int(a.loc[(asm, "loss"), "n_q10"])
    out[f"asm_{asm}_cn_nq10"] = int(a.loc[(asm, "cn"), "n_q10"])
    out[f"asm_{asm}_contig_n50_kb"] = float(a.loc[(asm, "loss"), "contig_n50"]) / 1e3
    out[f"asm_{asm}_contig_n50_mb"] = float(a.loc[(asm, "loss"), "contig_n50"]) / 1e6

# lineage
li = rd("lineage.tsv").set_index("set")
out["lineage_n_driver_genes"] = int(li.loc["drivers_p01", "n_genes"])
out["lineage_driver_median_fracL_pct"] = 100 * float(li.loc["drivers_p01", "median_fracL_other_cetaceans"])
out["lineage_driver_share_ge_half_pct"] = 100 * float(li.loc["drivers_p01", "share_fracL_ge_half"])
out["lineage_driver_share_L_both_other_porpoise_pct"] = 100 * float(li.loc["drivers_p01", "share_L_both_other_porpoise"])
out["lineage_all_porp_minor_n"] = int(li.loc["all_porp_minor", "n_genes"])
out["lineage_all_porp_minor_median_fracL_pct"] = 100 * float(li.loc["all_porp_minor", "median_fracL_other_cetaceans"])

# count model
g = rd("glm_loso.tsv").set_index("dropped")
out["glm_full_frac_p05_pct"] = 100 * float(g.loc["none", "glm_frac_p05"])
out["glm_full_porp_minor_p001_pct"] = 100 * float(g.loc["none", "porp_minor_p001"])
out["glm_full_n_p001"] = int(g.loc["none", "n_p001"])
out["glm_noporp_frac_p05_pct"] = 100 * float(g.loc[PORP, "glm_frac_p05"])
out["glm_noferret_frac_p05_pct"] = 100 * float(g.loc[FERRET, "glm_frac_p05"])
single = g.drop(index=["none", "domestic_forms", "domestic_forms_and_porpoise"])
out["glm_loso_lowest_species"] = single.glm_frac_p05.idxmin()
out["glm_loso_second_species"] = single.glm_frac_p05.sort_values().index[1]
others = single.drop(index=[FERRET, PORP]).glm_frac_p05
out["glm_loso_others_min_pct"] = 100 * float(others.min())
out["glm_loso_others_max_pct"] = 100 * float(others.max())
out["glm_domestic_removed_frac_p05_pct"] = 100 * float(g.loc["domestic_forms", "glm_frac_p05"])
out["glm_domestic_removed_n_species"] = int(g.loc["domestic_forms", "n_species"])
out["glm_domestic_n_removed"] = out["n_species"] - out["glm_domestic_removed_n_species"]
out["glm_domestic_porpoise_removed_frac_p05_pct"] = 100 * float(g.loc["domestic_forms_and_porpoise", "glm_frac_p05"])
out["glm_full_frac_pos_p05_pct"] = 100 * float(g.loc["none", "frac_pos_p05"])

# single-source species (exploratory)
s = rd("single_source.tsv").set_index("analysis")
for lab in s.index:
    out[f"src_{lab}_n"] = int(s.loc[lab, "n"])
    out[f"src_{lab}_n_single"] = int(s.loc[lab, "n_single_source"])
    out[f"src_{lab}_beta"] = float(s.loc[lab, "beta"])
    out[f"src_{lab}_p"] = float(s.loc[lab, "p"])
    out[f"src_{lab}_qb_beta"] = float(s.loc[lab, "qb_beta"])
    out[f"src_{lab}_qb_p"] = float(s.loc[lab, "qb_p"])
mm = rd("single_source_mammals.tsv")
mm["prev"] = mm.k / mm.n
out["src_mammals_median_prev_single_pct"] = 100 * float(mm.prev[mm.src1 == 1].median())
out["src_mammals_median_prev_multi_pct"] = 100 * float(mm.prev[mm.src1 == 0].median())
out["src_mammals_n_single_zero"] = int(((mm.src1 == 1) & (mm.k == 0)).sum())
bb = rd("single_source_birds.tsv")
bb["prev"] = bb.k / bb.n
out["src_birds_median_prev_single_pct"] = 100 * float(bb.prev[bb.src1 == 1].median())
out["src_birds_median_prev_multi_pct"] = 100 * float(bb.prev[bb.src1 == 0].median())

out["parameters"] = {"min_species_per_test": 10, "min_minor_class": 4, "min_orders_minor": 2, "q_threshold": 0.1,
                     "p_threshold": 0.05, "continuity_correction": 0.5, "copy_number_cap": 4, "null_traits": 1000,
                     "driver_p_threshold": 0.01, "p_strict": 0.001}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True, default=float) + "\n")
print(json.dumps({k: v for k, v in out.items() if not isinstance(v, dict)}, indent=0, default=float)[:6000])

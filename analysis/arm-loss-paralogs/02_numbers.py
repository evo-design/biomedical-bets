#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (reads results/ and prior_art_status.tsv only)."""
import json
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"
summ = json.load(open(R / "summary.json"))
sl = pd.read_csv(R / "sl_pairs.tsv", sep="\t")
foc = pd.read_csv(R / "focus_pairs.tsv", sep="\t")
arms = pd.read_csv(R / "arm_landscape.tsv", sep="\t").set_index("arm")
dos = pd.read_csv(R / "dosage_genes.tsv", sep="\t")
pa = pd.read_csv(A / "prior_art_status.tsv", sep="\t")

passing = sl[sl["pass"]]
assert set(zip(pa["A"], pa["B"])) == set(zip(passing["A"], passing["B"])), "prior-art table must list exactly the passing pairs"
fail = sl[~sl["pass"]]


def pair_block(row):
    out = {k: row[k] for k in ["n_loss", "n_diploid", "lineages_neg", "lineages_tested"]}
    out.update({k: float(row[k]) for k in ["d_loss", "d_lo", "d_hi", "p_two_sided", "r_expr", "relcn_loss_mean", "relcn_diploid_mean",
                                           "pct_mrna_remaining_linearTPM", "pct_expected_from_relcn"]})
    out["n_loss"], out["n_diploid"] = int(out["n_loss"]), int(out["n_diploid"])
    out["lineages_neg"], out["lineages_tested"] = int(out["lineages_neg"]), int(out["lineages_tested"])
    out["r_expr_signed"] = -out["r_expr"]  # page sign convention: positive = lower partner mRNA, stronger dependency
    s = sl[(sl["A"] == row["A"]) & (sl["B"] == row["B"])]
    if len(s):
        out["fdr_loss"] = float(s["fdr_loss"].iloc[0])
        out["in_reference_set"] = True
        out["passes"] = bool(s["pass"].iloc[0])
    if row["rnai"] == "ok":
        out.update({"rnai_d": float(row["d_rnai"]), "rnai_p": float(row["p_rnai"]), "rnai_n_loss": int(row["n_loss_rnai"]),
                    "rnai_n_diploid": int(row["n_diploid_rnai"])})
    return out


pairs = {f"{r['A']}_{r['B']}": pair_block(r) for _, r in foc.iterrows()}
title = ["CRKL_CRK", "RBBP4_RBBP7", "RBM26_RBM27", "CUL4A_CUL4B"]
td = [pairs[k]["d_loss"] for k in title]

other_new = {}
for a, b in [("DSTN", "CFL1"), ("TRA2A", "TRA2B"), ("UPF3A", "UPF3B"), ("ACO1", "IREB2"), ("EPC1", "EPC2"), ("ASF1A", "ASF1B"),
             ("VPS26B", "VPS26A"), ("DYNC1LI1", "DYNC1LI2"), ("KHSRP", "FUBP1")]:
    s = sl[(sl["A"] == a) & (sl["B"] == b)].iloc[0]
    other_new[f"{a}_{b}"] = {"d_loss": float(s["d_loss"]), "rnai_d": float(s["d_rnai"]), "rnai_p": float(s["p_rnai"])}

# Published passing pairs: shifts against the four bet pairs, and RNAi agreement (negative change with two-sided P below 0.05)
pub = passing.merge(pa[["A", "B", "status"]], on=["A", "B"], validate="one_to_one")
pub = pub[pub["status"] == "published"]
pub_larger = pub[pub["d_loss"] < min(td)]
pub_smaller = pub[pub["d_loss"] >= min(td)]
pub_rnai = pub[pub["rnai"] == "ok"]
pub_agree = (pub_rnai["d_rnai"] < 0) & (pub_rnai["p_rnai"] < 0.05)
published_pairs = {
    "n": int(len(pub)),
    "n_larger_shift_than_every_bet_pair": int(len(pub_larger)),
    "larger_d_min": float(pub_larger["d_loss"].min()), "larger_d_max": float(pub_larger["d_loss"].max()),
    "smaller": {f"{r['A']}_{r['B']}": {"d_loss": float(r["d_loss"])} for _, r in pub_smaller.iterrows()},
    "n_in_rnai": int(len(pub_rnai)), "n_not_in_rnai": int(len(pub) - len(pub_rnai)),
    "n_rnai_agree": int(pub_agree.sum()),
    "rnai_not_agree": {f"{r['A']}_{r['B']}": {"rnai_d": float(r["d_rnai"]), "rnai_p": float(r["p_rnai"])}
                       for _, r in pub_rnai[~pub_agree].iterrows()},
}

counts = pa["status"].value_counts()
ratio =dos["pct_remaining_linearTPM"] / dos["pct_expected_from_relcn"]

nums = {
    "census": {
        "n_lines": summ["n_lines"], "n_catalogue_pairs": summ["n_catalogue_pairs"], "n_pairs_tested": summ["n_pairs_tested"],
        "n_reference_pairs": summ["n_sl"], "n_pass": summ["n_pass"], "n_fail": summ["n_fail"],
        "pct_fail": 100 * summ["n_fail"] / summ["n_sl"],
        "n_fail_negative": summ["n_fail_negative"], "pct_fail_negative": 100 * summ["n_fail_negative"] / summ["n_fail"],
        "fail_median_d": summ["fail_median_d"], "sign_test_p": summ["sign_test_p_fail_negative"],
        "n_pass_mann_whitney": summ["n_pass_mw"], "n_pass_bh_within_reference": summ["n_pass_within"],
        "pct_fail_bh_within_reference": 100 * (summ["n_sl"] - summ["n_pass_within"]) / summ["n_sl"],
        "n_reference_deep_deletion": summ["n_sl_deep_support"], "n_reference_deep_deletion_pass": summ["n_sl_deep_support_pass"],
        "n_pass_with_rnai": int(passing["d_rnai"].notna().sum()),
        "pass_median_r": float(passing["r_expr"].median()), "fail_median_r": float(fail["r_expr"].median()),
        "pass_median_r_signed": -float(passing["r_expr"].median()), "fail_median_r_signed": -float(fail["r_expr"].median()),
        "pass_median_n_loss": float(passing["n_loss"].median()), "fail_median_n_loss": float(fail["n_loss"].median()),
    },
    "prior_art": {
        "n_published": int(counts.get("published", 0)),
        "n_not_in_main_text": int(len(pa) - counts.get("published", 0)),
        "n_no_statement": int(counts.get("none", 0)), "n_partly": int(counts.get("partly", 0)),
        "n_reverse_rows": int(counts.get("reverse", 0)), "n_table_row": int(counts.get("table_row", 0)),
    },
    "arms": {a: {"n_loss": int(arms.loc[a, "n_loss"]), "pct_loss": 100 * float(arms.loc[a, "frac_loss"])} for a in ["22q", "1p", "13q", "17p", "18q", "8p"]},
    "pairs": pairs,
    "published_passing_pairs": published_pairs,
    "title_d_min": min(td), "title_d_max": max(td),
    "other_new_instances": other_new,
    "dosage": {"n_genes": int(len(dos)), "n_arms": int(dos["arm"].nunique()),
               "median_pct_linearTPM": float(dos["pct_remaining_linearTPM"].median()),
               "median_pct_expected": float(dos["pct_expected_from_relcn"].median()),
               "median_obs_over_expected": float(ratio.median())},
}
# sensitivity of the title and published pairs: sex as a covariate, and a diploid group capped above (results/sensitivity_pairs.tsv)
sens = pd.read_csv(R / "sensitivity_pairs.tsv", sep="\t")
nums["sensitivity"] = {}
for v, g in sens.groupby("variant"):
    key = v.replace(" ", "_")
    blk = {f"{r['A']}_{r['B']}": {"d_loss": float(r["d_loss"]), "p_two_sided": float(r["p_two_sided"]),
                                   "n_loss": int(r["n_loss"]), "n_diploid": int(r["n_diploid"]),
                                   "relcn_diploid_mean": float(r["relcn_diploid_mean"])} for _, r in g.iterrows()}
    tv = [blk[k]["d_loss"] for k in title]
    blk["title_d_min"], blk["title_d_max"] = min(tv), max(tv)
    blk["title_p_max"] = max(blk[k]["p_two_sided"] for k in title)
    nums["sensitivity"][key] = blk
json.dump(nums, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: nums[k] for k in ["census", "prior_art", "published_passing_pairs", "arms", "dosage"]}, indent=1))
for k in title + ["PPP2CB_PPP2CA", "NDEL1_NDE1", "VPS4B_VPS4A", "BTRC_FBXW11", "MTAP_PRMT5", "FOCAD_PELO", "HDAC1_RBBP7", "UPF3A_UPF3B"]:
    p = pairs[k]
    print(k, {x: (round(v, 4) if isinstance(v, float) else v) for x, v in p.items()})

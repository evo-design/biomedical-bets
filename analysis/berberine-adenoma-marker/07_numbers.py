"""Collect every number shown on the page into numbers.json (rounding and derived values computed here)."""
import json

import numpy as np
import pandas as pd

from common import HERE, RES, PRINTED, TRIAL, write_json

S = json.load(open(RES / "stats.json"))
P = json.load(open(RES / "power.json"))
DOC = json.load(open(RES / "documents.json"))
C = pd.read_csv(RES / "counts.tsv", sep="\t").set_index(["panel", "group"])
V = pd.read_csv(RES / "violin_dropone.tsv", sep="\t").set_index(["panel", "group"])
VL = pd.read_csv(RES / "violin_lines.tsv", sep="\t")
A = pd.read_csv(RES / "test_audit.tsv", sep="\t")
I = S["interaction"]


def r(x, d):
    return float(round(float(x), d))


def ap(panel, test, dig):
    return float(A[(A.panel == panel) & (A.test == test) & (A.digitization == dig)].p.iloc[0])


n = {}
# ---------------------------------------------------------------- the count
n["count"] = dict(
    implied_n_placebo=S["implied_n_S6M"], implied_n_berberine=S["implied_n_6A"],
    p_two_sided_at_32=r(S["pearson_p_S6M_n32"], 6), p_two_sided_at_33=r(S["pearson_p_S6M_n33"], 6),
    p_two_sided_at_32_4dp=r(S["pearson_p_S6M_n32"], 4),
    p_berberine_at_30=r(S["pearson_p_6A_n30"], 6),
    one_sided_p_n30_34_min=r(min(S["pearson_p_one_sided_S6M_n30_34"]), 4),
    one_sided_p_n30_34_max=r(max(S["pearson_p_one_sided_S6M_n30_34"]), 4),
    marks={f"{p}_{g}": int(C.loc[(p, g), "final_count"]) for p, g in C.index},
    marks_auto={f"{p}_{g}": int(C.loc[(p, g), "auto_count"]) for p, g in C.index},
    placebo_total=int(C.loc[("S6M", "Rec"), "final_count"] + C.loc[("S6M", "Non-rec"), "final_count"]),
    berberine_total=int(C.loc[("6A", "Rec"), "final_count"] + C.loc[("6A", "Non-rec"), "final_count"]),
    stated_placebo_total=PRINTED["S6M_n_stated"], abstract_stated_total=S["integers"]["stated_total"],
    plotted_total=S["integers"]["plotted_total"],
    extra_placebo=int(C.loc[("S6M", "Rec"), "final_count"] + C.loc[("S6M", "Non-rec"), "final_count"]) - PRINTED["S6M_n_stated"],
    scatter_r_placebo=r(S["scatter_S6M"]["r"], 4), scatter_p_placebo=r(S["scatter_S6M"]["p"], 4),
    scatter_r_berberine=r(S["scatter_6A"]["r"], 4), scatter_p_berberine=r(S["scatter_6A"]["p"], 4),
    cross_panel_mad_min=r(S["cross_panel_mad_min"], 3), cross_panel_mad_max=r(S["cross_panel_mad_max"], 3),
    jitter_sigma=r(S["jitter_sigma"], 3), jitter_sigma_measured=r(S["jitter_sigma_raw"], 4),
)
# violin lines
e = V.loc[("6E", "Rec")]
lines_6e = [float(x) for x in str(e["lines"]).split(";")]
b = V.loc[("6B", "Non-rec")]
f = V.loc[("6F", "Non-rec")]
fr = V.loc[("6F", "Rec")]
en = V.loc[("6E", "Non-rec")]
n["violin"] = dict(
    lines_6e_rec=[r(x, 3) for x in lines_6e], quartiles_17=[r(e.q1, 3), r(e["median"], 3), r(e.q3, 3)],
    gap_6e_rec_all17=r(e.full_max_gap, 4), gap_6e_rec_best16=r(e.dropone_min_gap, 3),
    gap_ratio_6e=r(e.dropone_min_gap / e.full_max_gap, 0), subsets_as_good_6e=int(e.dropone_as_good),
    n_subsets_6e=int(e.n_marks),
    gap_6b_non_all15=r(b.full_max_gap, 4), gap_6b_non_best14=r(b.dropone_min_gap, 3),
    subsets_as_good_6b=int(b.dropone_as_good),
    gap_6f_non_all16=r(f.full_max_gap, 4), gap_6f_non_best15=r(f.dropone_min_gap, 3),
    gap_6f_rec_all17=r(fr.full_max_gap, 4), gap_6f_rec_best16=r(fr.dropone_min_gap, 3),
    gap_6e_non_all16=r(en.full_max_gap, 4), gap_6e_non_best15=r(en.dropone_min_gap, 3),
    columns_with_lines=int(len(V)), columns_no_subset_as_good=int((V.dropone_as_good == 0).sum()),
    n_lines=int(len(VL)),
)
# ---------------------------------------------------------------- the tests
n["tests"] = dict(
    p_6b_student_2s=[r(ap("6B", "student_2s", d), 3) for d in ("violin", "scatter")],
    p_6b_student_1s=[r(ap("6B", "student_1s", d), 4) for d in ("violin", "scatter")],
    p_6b_welch_2s=[r(ap("6B", "welch_2s", d), 3) for d in ("violin", "scatter")],
    p_6b_mwu_2s=r(ap("6B", "mwu_2s", "violin"), 3),
    p_6b_student_2s_mean=r(np.mean([ap("6B", "student_2s", d) for d in ("violin", "scatter")]), 2),
    p_6c_student_2s=[r(ap("6C", "student_2s", d), 4) for d in ("violin", "scatter")],
    p_6e_student_2s=[r(ap("6E", "student_2s", d), 3) for d in ("violin", "scatter")],
    p_6f_student_2s=[r(ap("6F", "student_2s", d), 3) for d in ("violin", "scatter")],
    verdicts=S["test_verdict"],
    paired_share_pct={k: r(100 * v["share_within_5pct"], 1) for k, v in S["paired"].items() if k != "6B_and_6C_shared"},
    paired_joint_share_pct=r(100 * S["paired"]["6B_and_6C_shared"]["share_within_5pct"], 2),
    paired_joint_hits=S["paired"]["6B_and_6C_shared"]["hits"],
    paired_joint_n=S["paired"]["6B_and_6C_shared"]["n_pairings"],
    dropone_both=S["placebo_dropone"]["both_reproduce"], dropone_n=S["placebo_dropone"]["n"],
    dropone_p6e_range=[r(S["placebo_dropone"]["p6e_min"], 3), r(S["placebo_dropone"]["p6e_max"], 3)],
    dropone_p6f_range=[r(S["placebo_dropone"]["p6f_min"], 3), r(S["placebo_dropone"]["p6f_max"], 3)],
    full33_p6e=r(S["placebo_dropone"]["full_p6e"], 3), full33_p6f=r(S["placebo_dropone"]["full_p6f"], 3),
    jitter_draws=S["jitter_draws"], random_pairings=S["random_pairings"],
)
# ---------------------------------------------------------------- the interaction
def blk(k, d=2):
    x = I[k]
    return dict(diff_berberine=r(x["diff_berberine"], d), diff_placebo=r(x["diff_placebo"], d),
                diff_berberine_3dp=r(x["diff_berberine"], 3), diff_placebo_3dp=r(x["diff_placebo"], 3),
                welch_p_berberine=r(x["welch_p_berberine"], 4), welch_p_placebo=r(x["welch_p_placebo"], 2),
                did=r(x["did"], 2), did_lo=r(x["lo"], 2), did_hi=r(x["hi"], 2), did_p=r(x["p"], 2),
                did_3dp=r(x["did"], 3),
                ror=r(x["ror"], 2), ror_lo=r(x["ror_lo"], 3), ror_hi=r(x["ror_hi"], 2), ror_p=r(x["ror_p"], 3), ror_lrt_p=r(x["ror_lrt_p"], 3),
                ror_lo_2dp=r(x["ror_lo"], 2))


n["interaction"] = dict(
    NNMT=blk("NNMT"), DNMT1=blk("DNMT1"), score=blk("score"),
    joint_lr=r(I["joint"]["lr"], 2), joint_p=r(I["joint"]["p"], 2),
    quadrant_ror=r(I["quadrant"]["ror"], 2), quadrant_lo=r(I["quadrant"]["ror_lo"], 3),
    quadrant_hi=r(I["quadrant"]["ror_hi"], 2), quadrant_p=r(I["quadrant"]["p"], 2),
    quadrant_berberine=I["quadrant"]["berberine_in_rec_non_out_rec_non"],
    quadrant_placebo=I["quadrant"]["placebo_in_rec_non_out_rec_non"],
    reweighted_pct={k: r(100 * v, 1) for k, v in I["reweighted_risk"].items()},
    sd_dnmt1_rec_placebo=r(I["sd"]["placebo_DNMT1_rec"], 2), sd_dnmt1_rec_berberine=r(I["sd"]["berberine_DNMT1_rec"], 2),
    sd_nnmt_rec_placebo=r(I["sd"]["placebo_NNMT_rec"], 2), sd_nnmt_rec_berberine=r(I["sd"]["berberine_NNMT_rec"], 2),
    per_units=0.5,
)
# ---------------------------------------------------------------- the settling study
an = P["analytic_difference"]
n["power"] = dict(
    n80_dnmt1=P["n80_dnmt1_logistic"], n80_dnmt1_recurrent=P["n80_dnmt1_logistic"] // 2,
    n80_joint=P["n80_joint"], n80_joint_recurrent=P["n80_joint"] // 2,
    power_at_n80_dnmt1=r(P["power_at_n80_dnmt1"], 2), power_at_n80_joint=r(P["power_at_n80_joint"], 2),
    power_at_40_dnmt1_pct=r(100 * P["power_near_published"]["power_dnmt1_logistic"], 1),
    power_at_40_joint_pct=r(100 * P["power_near_published"]["power_joint"], 1),
    published_per_arm_approx=P["size_near_published"],
    difference_dnmt1_per_arm=an["DNMT1"]["per_arm"], difference_dnmt1_per_arm_rounded=int(round(an["DNMT1"]["per_arm"], -2)),
    difference_nnmt_per_arm=an["NNMT"]["per_arm"], nsim=P["nsim"], size_min=min(P["sizes"]), size_max=max(P["sizes"]),
    size_step=P["sizes"][1] - P["sizes"][0],
    trial_recurrences_berberine=TRIAL["berberine"][0],
    published_berberine=n["count"]["berberine_total"], published_placebo=n["count"]["placebo_total"],
)
# ---------------------------------------------------------------- the record
n["record"] = dict(
    registry_mentions=sum(DOC["registry_term_counts"].values()), protocol_mentions=sum(DOC["protocol_term_counts"].values()),
    registry_centres=DOC["registry_n_locations"], oa_package_files=DOC["oa_package_n_files"],
    crossref_updates=0 if not (DOC["crossref_update_to"] or DOC["crossref_updated_by"] or DOC["crossref_relation"]) else 1,
    pubmed_comments_corrections=DOC["pubmed_comments_corrections"],
    trial_pct_berberine=r(S["integers"]["trial_berberine_pct"], 1), trial_pct_placebo=r(S["integers"]["trial_placebo_pct"], 1),
    trial_n=S["integers"]["trial_n"],
)
write_json(HERE / "numbers.json", n)
print(json.dumps(n, indent=1)[:4000])

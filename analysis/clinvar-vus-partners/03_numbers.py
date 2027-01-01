"""Collect every number shown on the page into numbers.json (rounded as displayed, derived values computed here)."""
import csv
import json

from statsmodels.stats.proportion import proportion_confint

from common import A, RES

S = json.loads((RES / "summary.json").read_text())
F = json.loads((RES / "flag_reasons.json").read_text())


def tsv(name):
    with open(RES / name) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def pct(k, n, d=1):
    return round(100 * k / n, d) + 0.0


def wilson(k, n):
    lo, hi = proportion_confint(k, n, alpha=0.05, method="wilson")
    return [round(100 * lo, 1) + 0.0, round(100 * hi, 1) + 0.0]


C1, C2 = "2020-12>2022-12>2025-01", "2022-12>2025-01>2026-12"
co = {(r["cohort"], r["dir"], r["outcome"]): int(r["n"]) for r in tsv("cohort_outcomes.tsv")}


def n_dir(c, d, out=None):
    return sum(v for (cc, dd, oo), v in co.items() if cc == c and dd == d and (out is None or oo == out))


ctl = {r["cohort"]: {k: int(v) for k, v in r.items() if k != "cohort"} for r in tsv("controls.tsv")}
mat = {(r["cohort"], r["dir"]): r for r in tsv("matched_controls.tsv")}
br = {r["interval"]: {k: int(v) for k, v in r.items() if k != "interval"} for r in tsv("broad.tsv")}

traj = S["trajectories"]
fol = S["followed"]
o = S["outcomes"]
n = {
    "snapshots": ["2020-12", "2022-12", "2025-01", "2026-12"],
    "baseline_pairs": {"early": S["baseline_pairs"][C1], "late": S["baseline_pairs"][C2]},
    "baseline_pairs_total": S["baseline_pairs"][C1] + S["baseline_pairs"][C2],
    "baseline_variants_both": S["baseline_variants_both"], "baseline_variants_distinct": S["baseline_variants_distinct"],
    "trajectories": traj,
    "trajectories_early": S["trajectories_by_cohort"][C1], "trajectories_late": S["trajectories_by_cohort"][C2],
    "followed": fol, "opposite": S["opposite"],
    "still_uncertain": o["still_uncertain"], "unavailable": o["unavailable"],
    "still_uncertain_pct": pct(o["still_uncertain"], traj),
    "followed_pct": pct(fol, traj),
    "followed_ci": wilson(fol, fol + S["opposite"]),
    "followed_P": S["followed_by_dir"]["P"], "followed_B": S["followed_by_dir"]["B"],
    "opposite_P": S["opposite_by_dir"]["P"], "opposite_B": S["opposite_by_dir"]["B"],
    "followed_genes": S["followed_genes"],
    "lead_P_total": n_dir(C1, "P") + n_dir(C2, "P"), "lead_B_total": n_dir(C1, "B") + n_dir(C2, "B"),
    "followed_P_pct": pct(S["followed_by_dir"]["P"], n_dir(C1, "P") + n_dir(C2, "P")),
    "followed_B_pct": pct(S["followed_by_dir"]["B"], n_dir(C1, "B") + n_dir(C2, "B")),
    "followed_P_early": co[(C1, "P", "followed")], "followed_P_late": co[(C2, "P", "followed")],
    "followed_B_early": co[(C1, "B", "followed")], "followed_B_late": co[(C2, "B", "followed")],
    "lead_P_late": n_dir(C2, "P"), "lead_P_early": n_dir(C1, "P"),
    "followed_early": co[(C1, "P", "followed")] + co[(C1, "B", "followed")],
    "followed_late": co[(C2, "P", "followed")] + co[(C2, "B", "followed")],
    "followed_version_up": S["followed_version_up"],
    "agreeing_pairs": S["followed_lead_same_at_end"],
    "agreeing_still_flagged": S["followed_lead_same_conflict_end"],
    "agreeing_still_flagged_pct": pct(S["followed_lead_same_conflict_end"], S["followed_lead_same_at_end"]),
    "flag_other_uncertain_only": F["reasons"]["other_uncertain_only"],
    "flag_other_opposite": F["reasons"].get("other_opposite", 0),
    "flag_other": F["reasons"].get("flagged_other", 0),
    "trajectories_flagged_end": S["trajectories_conflict_end"],
    "trajectories_flagged_end_pct": pct(S["trajectories_conflict_end"], traj),
    "group_involved": S["followed_group_involved"],
    "group_roles": S["followed_group_roles"],
    "group_free": S["followed_group_roles"]["neither"],
    # controls: partners in pairs where both stayed uncertain at the middle release
    "control_orientations": {"early": ctl[C1]["orientations"], "late": ctl[C2]["orientations"]},
    "control_to_P": {"early": ctl[C1]["to_P"], "late": ctl[C2]["to_P"]},
    "control_to_B": {"early": ctl[C1]["to_B"], "late": ctl[C2]["to_B"]},
    "control_moves": {"early": ctl[C1]["to_P"] + ctl[C1]["to_B"], "late": ctl[C2]["to_P"] + ctl[C2]["to_B"]},
    "control_P_share": {"early": pct(ctl[C1]["to_P"], ctl[C1]["to_P"] + ctl[C1]["to_B"]),
                        "late": pct(ctl[C2]["to_P"], ctl[C2]["to_P"] + ctl[C2]["to_B"])},
    "control_B_share": {"early": pct(ctl[C1]["to_B"], ctl[C1]["to_P"] + ctl[C1]["to_B"]),
                        "late": pct(ctl[C2]["to_B"], ctl[C2]["to_P"] + ctl[C2]["to_B"])},
    "control_to_P_rate_late": pct(ctl[C2]["to_P"], ctl[C2]["orientations"], 2),
    "case_to_P_rate_late": pct(co[(C2, "P", "followed")], n_dir(C2, "P")),
    "matched": {f"{c}_{d}": {"cases": int(mat[(cc, d)]["matched_cases"]), "moves": int(mat[(cc, d)]["moves"]),
                             "case_pct": pct(float(mat[(cc, d)]["case_rate"]), 1),
                             "control_pct": pct(float(mat[(cc, d)]["control_rate"]), 1, 2)}
                for c, cc in (("early", C1), ("late", C2)) for d in ("P", "B")},
    "broad": {},
}
for key, iv in (("y2022_2025", "2022-12>2025-01"), ("y2025_2026", "2025-01>2026-12")):
    b = br[iv]
    n["broad"][key] = {
        "variants": b["variants"], "vus_scv": b["vus_scv"], "moved": b["all_moved"], "same": b["all_same"],
        "opposite": b["all_moved"] - b["all_same"], "same_pct": pct(b["all_same"], b["all_moved"], 2),
        "same_ci": wilson(b["all_same"], b["all_moved"]),
        "moved_P": b["all_moved_dirP"], "same_P": b["all_same_dirP"], "same_P_pct": pct(b["all_same_dirP"], b["all_moved_dirP"]),
        "moved_B": b["all_moved_dirB"], "same_B": b["all_same_dirB"], "same_B_pct": pct(b["all_same_dirB"], b["all_moved_dirB"]),
        "excl_vus": b["excl_vus"], "excl_moved": b["excl_moved"], "excl_same": b["excl_same"],
        "excl_same_pct": pct(b["excl_same"], b["excl_moved"]), "excl_ci": wilson(b["excl_same"], b["excl_moved"]),
        "excl_moved_P": b["excl_moved_dirP"], "excl_moved_B": b["excl_moved_dirB"],
    }
ev = [r for r in tsv("events.tsv") if r["outcome"] == "followed"]
genes = {}
for r in ev:
    genes[r["gene"]] = genes.get(r["gene"], 0) + 1
top = sorted(genes.items(), key=lambda kv: (-kv[1], kv[0]))[0]
n["top_gene"], n["top_gene_n"] = top[0], top[1]
un = [r for r in tsv("events.tsv") if r["outcome"] == "unavailable"]
n["unavailable_ineligible"] = sum(r["foll_famE"] == "INELIG" for r in un)
n["unavailable_absent"] = sum(r["foll_famE"] == "NA" for r in un)
n["unavailable_P"], n["unavailable_B"] = S["unavailable_by_dir"]["P"], S["unavailable_by_dir"]["B"]
n["unavailable_P_pct"] = pct(n["unavailable_P"], n["lead_P_total"])
n["unavailable_B_pct"] = pct(n["unavailable_B"], n["lead_B_total"], 2)
n["ineligible_end"] = S["ineligible_end"]
n["controls_first_cohort"] = S["controls_first_cohort"]
n["controls_first_cohort_in_second"] = S["controls_first_cohort_in_second"]
n["controls_first_cohort_in_second_pct"] = pct(S["controls_first_cohort_in_second"], S["controls_first_cohort"])
n["controls_first_cohort_to_second_trajectories"] = S["controls_first_cohort_to_second_trajectories"]
(A / "numbers.json").write_text(json.dumps(n, indent=1, sort_keys=True) + "\n")
print(json.dumps(n, indent=1, sort_keys=True))

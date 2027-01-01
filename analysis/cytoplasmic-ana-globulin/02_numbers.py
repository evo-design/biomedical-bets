#!/usr/bin/env python3
"""Collect the numbers shown on the page into numbers.json (from results/ only); display rounding is done here."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
R = HERE / "results"
models = pd.read_csv(R / "models.tsv", sep="\t")
paired = pd.read_csv(R / "paired.tsv", sep="\t").set_index("group")
bands = pd.read_csv(R / "bands.tsv", sep="\t")
grades = pd.read_csv(R / "grades.tsv", sep="\t")
S = json.load(open(R / "summary.json"))
SCR = json.load(open(R / "screen.json"))


def m(wave, model, outcome="globulin"):
    r = models[(models.wave == wave) & (models.model == model) & (models.outcome == outcome)]
    assert len(r) == 1, (wave, model, outcome)
    r = r.iloc[0]
    return {"beta": round(float(r.beta), 3), "lo": round(float(r.lo), 3), "hi": round(float(r.hi), 3),
            "p": float(r.p), "n": int(r.n), "n_pos": int(r.n_pos), "df": int(r.df),
            "beta_raw": float(r.beta), "lo_raw": float(r.lo), "hi_raw": float(r.hi)}


def wilson(k, n, z=1.959963984540054):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return float(c - h), float(c + h)


E, L = "1999-2004", "2011-2012"
out = {"models": {}}
for wave in (E, L):
    key = "early" if wave == E else "late"
    out["models"][key] = {
        "cyt": m(wave, "newer cytoplasmic call vs not"),
        "cyt_no_nuclear": m(wave, "newer cytoplasmic call vs not, no nuclear staining"),
        "cyt_glob_below4": m(wave, "newer cytoplasmic call vs not, globulin below 4 g/dL"),
        "faint_vs_none": m(wave, "faint (grade 1) cytoplasmic staining vs none"),
        "nuclear_only": m(wave, "nuclear-only staining vs negative (no cytoplasmic staining)"),
        "total_protein": m(wave, "newer cytoplasmic call vs not", "total protein"),
        "albumin": m(wave, "newer cytoplasmic call vs not", "albumin"),
    }
out["models"]["earlier_test"] = {
    "call": m(E, "earlier cytoplasmic call (3+ or 4+) vs not"),
    "ge2": m(E, "earlier cytoplasm grade 2+ or more vs less"),
    "per_grade": m(E, "earlier cytoplasm grade, per grade"),
    "newer_only_vs_earlier_only": m(E, "newer-only vs earlier-only call"),
    "newer_within_earlier_grade12": m(E, "newer cytoplasmic call vs not, within earlier grade 1 or 2"),
}
out["models"]["earlier_test"]["per_grade"]["p_2"] = round(out["models"]["earlier_test"]["per_grade"]["p"], 3)
out["models"]["earlier_test"]["ge2"]["p_3"] = round(out["models"]["earlier_test"]["ge2"]["p"], 3)

for wave in (E, L):
    key = "early" if wave == E else "late"
    s = S[wave]
    out[key] = {
        "n": s["n"], "n_globulin": s["n_globulin"], "n_cyt": s["n_cyt"], "n_cyt_grade1": s["n_cyt_grade1"],
        "n_cyt_no_nuclear": s["n_cyt_no_nuclear"], "n_cyt_globulin_ge4": s["n_cyt_globulin_ge4"],
        "cyt_prev_pct": round(100 * s["cyt_prev_weighted"], 1),
        "crude_globulin_cyt": round(s["crude_globulin_cyt"], 2), "crude_globulin_not": round(s["crude_globulin_not"], 2),
        "spearman_newer_grade": round(s["spearman_newer_grade"], 3),
    }
    b = bands[bands.wave == wave].reset_index(drop=True)
    out[key]["bands"] = {r.band: {"n": int(r.n), "n_pos": int(r.n_pos), "prev_pct": round(100 * r.prev, 1),
                                  "prev": float(r.prev), "lo": float(r.lo), "hi": float(r.hi)} for r in b.itertuples()}

p = S["paired"]
ip = {}
for g in paired.index:
    r = paired.loc[g]
    lo, hi = wilson(int(r.ip_hit), int(r.ip_tested))
    ip[g] = {"n": int(r.n), "ip_tested": int(r.ip_tested), "ip_hit": int(r.ip_hit),
             "ip_pct": round(100 * r.ip_hit / r.ip_tested, 1), "ip_frac": float(r.ip_hit / r.ip_tested),
             "ip_lo": lo, "ip_hi": hi,
             "globulin_mean": round(float(r.globulin_mean), 2), "globulin_lo": float(r.globulin_lo),
             "globulin_hi": float(r.globulin_hi), "globulin_mean_raw": float(r.globulin_mean)}
out["paired"] = {
    "n_both_tests": p["n_both_tests"], "n_earlier_call": p["n_earlier_call"], "n_newer_call": p["n_newer_call"],
    "n_both_calls": p["n_both_calls"], "n_either_call": p["n_either_call"],
    "n_earlier_only": ip["earlier only"]["n"], "n_newer_only": ip["newer only"]["n"], "n_neither": ip["neither"]["n"],
    "earlier_grade_nonzero": p["earlier_grade_nonzero"],
    "earlier_grade_nonzero_pct": round(100 * p["earlier_grade_nonzero"] / p["n_both_tests"], 1),
    "newer_grade_nonzero_pct": round(100 * p["newer_grade_nonzero"] / p["n_both_tests"], 1),
    "newer_pos_earlier_grade1or2": p["newer_pos_earlier_grade1or2"],
    "newer_pos_earlier_grade1or2_pct": round(100 * p["newer_pos_earlier_grade1or2"] / p["n_newer_call"]),
    "newer_pos_earlier_grade0": p["newer_pos_earlier_grade0"],
    "ip_tested_total": p["ip_tested_total"], "newer_pos_ip_tested": p["newer_pos_ip_tested"],
    "fisher_or": round(p["fisher_or"], 1), "fisher_p": round(p["fisher_p"], 5), "fisher_p_raw": p["fisher_p"],
    "spearman_earlier_grade": round(p["spearman_earlier_grade"], 3),
    "spearman_newer_grade": round(p["spearman_newer_grade"], 3),
    "spearman_earlier_grade_newer_negative": round(p["spearman_earlier_grade_newer_negative"], 3),
    "groups": ip,
}
out["grades"] = [{"test": r.test, "grade": str(r.grade), "n": int(r.n), "mean": round(float(r.mean), 2),
                  "mean_raw": float(r.mean), "lo": float(r.lo), "hi": float(r.hi)} for r in grades.itertuples()]
p_bonf = min(1.0, S["intersection"]["p_wave_max"] * SCR["n_screen"])
assert np.isclose(p_bonf, SCR["cyt_globulin_p_bonferroni"], rtol=1e-9)
out["intersection"] = {"n_screen": SCR["n_screen"], "n_series": SCR["n_series"], "n_outcomes": SCR["n_outcomes"],
                       "min_positives": SCR["min_positives"], "rank": SCR["cyt_globulin_rank"],
                       "p_bonferroni": round(p_bonf, 4), "p_bonferroni_raw": p_bonf}
out["ratio_cyt_over_nuclear_only"] = {
    k: round(out["models"][k]["cyt"]["beta_raw"] / out["models"][k]["nuclear_only"]["beta_raw"], 1)
    for k in ("early", "late")}

json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: out[k] for k in ("early", "late", "paired", "intersection", "ratio_cyt_over_nuclear_only")},
                 indent=1, sort_keys=True)[:6000])

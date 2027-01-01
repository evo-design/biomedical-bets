#!/usr/bin/env python3
"""Step 6: merge the per-step number files into numbers.json and add the derived values shown in the web text
(odds ratios, percentages, carrier frequency, the heterogeneity test for lymphoma, and the eczema-mediation bound)."""
import csv
import json
import math
from pathlib import Path

from scipy.stats import norm

HERE = Path(__file__).resolve().parent
R = HERE / "results"
src = {"locus (01_locus.py)": "numbers_locus.json",
       "conditional (02_conditional.py)": "numbers_conditional.json",
       "coloc (03_coloc.py)": "numbers_coloc.json",
       "phewas (04_phewas.py)": "numbers_phewas.json"}
out = {k: json.load(open(R / f)) for k, f in src.items()}
loc = out["locus (01_locus.py)"]
r = loc["r282c"]
rep = loc["replication"]

# Lymphoma: FinnGen against the combined non-Finnish estimate (Cochran's Q with two estimates).
fg_nhl = r["C3_NONHODGKIN_EXALLC"]
nf_nhl = rep["C3_NONHODGKIN_EXALLC|combined"]
z_het = (fg_nhl["beta"] - nf_nhl["beta"]) / math.sqrt(fg_nhl["se"] ** 2 + nf_nhl["se"] ** 2)

# Eczema-mediation bound for lymphoma. If the allele raised lymphoma risk only by adding eczema cases, and eczema
# multiplied lymphoma risk by RR_ASSUMED (a deliberately generous value), the per-allele lymphoma odds ratio would be
# about (1 + q1 (RR - 1)) / (1 + q0 (RR - 1)), with q0 the eczema prevalence among FinnGen participants and q1 the
# prevalence after applying the allele's eczema odds ratio (rare outcome, so risk ratio ~ odds ratio).
RR_ASSUMED = 3.0
ad = r["L12_ATOPIC"]
q0 = ad["n_cases"] / (ad["n_cases"] + ad["n_controls"])
odds1 = q0 / (1 - q0) * math.exp(ad["beta"])
q1 = odds1 / (1 + odds1)
or_mediated = (1 + q1 * (RR_ASSUMED - 1)) / (1 + q0 * (RR_ASSUMED - 1))


def ci(b, se):
    return [b - norm.isf(0.025) * se, b + norm.isf(0.025) * se]


der = {
    "or": {e: round(math.exp(v["beta"]), 2) for e, v in r.items()},
    "or_ci": {e: [round(math.exp(x), 2) for x in ci(v["beta"], v["se"])] for e, v in r.items()},
    "beta_2dp": {e: round(v["beta"], 2) for e, v in r.items()},
    "beta_3dp": {e: round(v["beta"], 3) for e, v in r.items()},
    "pct_lower_odds": {e: round(100 * (1 - math.exp(v["beta"]))) for e, v in r.items() if v["beta"] < 0},
    "pct_higher_odds": {e: round(100 * (math.exp(v["beta"]) - 1)) for e, v in r.items() if v["beta"] > 0},
    "af_finngen_pct_1dp": round(100 * loc["af_finngen"], 1),
    "carrier_pct_finngen_1dp": round(100 * 2 * loc["af_finngen"] * (1 - loc["af_finngen"]), 1),
    "carrier_one_in_finngen": round(1 / (2 * loc["af_finngen"] * (1 - loc["af_finngen"]))),
    "carrier_one_in_ukbb": round(1 / (2 * loc["af_ukbb"] * (1 - loc["af_ukbb"]))),
    "af_fold_rounded": round(loc["af_fold_finngen_over_ukbb"]),
    "gnomad_fin_over_nfe": round(loc["gnomad_af_fin"] / loc["gnomad_af_nfe"], 1),
    "nhl_nonfinnish_ci": [round(x, 2) for x in ci(nf_nhl["beta"], nf_nhl["se"])],
    "nhl_het_z": round(z_het, 2), "nhl_het_p": round(2 * norm.sf(abs(z_het)), 3),
    "nonthyroid_ukbb_ci": [round(x, 2) for x in ci(rep["AUTOIMMUNE_NONTHYROID|UKBB"]["beta"], rep["AUTOIMMUNE_NONTHYROID|UKBB"]["se"])],
    "mediation": {"rr_assumed": RR_ASSUMED, "ad_prev_pct_1dp": round(100 * q0, 1), "ad_prev_carrier_pct_1dp": round(100 * q1, 1),
                  "or_mediated": round(or_mediated, 3), "pct_mediated_odds": round(100 * (or_mediated - 1)),
                  "share_of_log_or": round(math.log(or_mediated) / fg_nhl["beta"], 2)},
    # distance from R282C (54,963,054) to the farthest linked variant
    "haplotype_span_mb": round(out["conditional (02_conditional.py)"]["partner_span_mb"][1] - 54963054 / 1e6, 2),
    "window_top_p": {ep: 10 ** -d["mlogp"] for ep, d in out["conditional (02_conditional.py)"]["window_top"].items()},
    "r282c_mlog10p": {e: -math.log10(v["p"]) for e, v in r.items()},
    "max_nonfinnish_power": max(v["power"] for k, v in rep.items() if k.endswith("|combined") and "UKBB file" not in k),
    "nonthyroid_cases_share_of_composite_pct": round(100 * r["AUTOIMMUNE_NONTHYROID"]["n_cases"] / r["AUTOIMMUNE"]["n_cases"]),
}


# Non-thyroid autoimmune conditional margins across the LD specifications of 02_conditional.py (in-sample r2 shifted by
# -0.03, 0, +0.03, and the SISu panel r2). Against the 13 variants with r2 >= 0.5, R282C must keep |z| >= 1.96 and no
# partner may reach 1.96 under every specification, as the page states.
with open(R / "conditional_calls.tsv", newline="") as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
nt = [x for x in rows if x["endpoint"] == "AUTOIMMUNE_NONTHYROID"]
if len(nt) != 4 or any(float(x["min_abs_z_lead_given_partner"]) < 1.96 or
                       float(x["max_abs_z_partner_given_lead_r2set"]) >= 1.96 for x in nt):
    raise RuntimeError(f"unexpected AUTOIMMUNE_NONTHYROID conditional results: {nt}")
fin = [x for x in nt if x["ld"] == "finngen"]
der["nonthyroid_shift_min_lead"] = round(min(float(x["min_abs_z_lead_given_partner"]) for x in fin), 2)
der["nonthyroid_shift_max_partner_r2set"] = round(max(float(x["max_abs_z_partner_given_lead_r2set"]) for x in fin), 2)
if any(x["strongest_partner"] != "12:55828338:G:C" for x in nt):
    raise RuntimeError("the strongest non-thyroid partner is not the credible-set variant 12:55828338:G:C")
der["nonthyroid_cs_extra_shift"] = {x["r2_shift"]: round(float(x["max_abs_z_partner_given_lead"]), 2) for x in fin}


def _finite(x):
    if isinstance(x, dict):
        return all(_finite(v) for v in x.values())
    if isinstance(x, list):
        return all(_finite(v) for v in x)
    return not isinstance(x, float) or math.isfinite(x)


if not _finite(der):
    raise RuntimeError(f"non-finite derived value: {der}")
out["derived (06_numbers.py)"] = der
json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(der, indent=1))

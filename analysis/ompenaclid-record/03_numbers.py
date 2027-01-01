"""Collect every number shown on the page into numbers.json (rounded as displayed, derived values computed here)."""
import json
from math import sqrt
from pathlib import Path

from scipy import stats

A = Path(__file__).resolve().parent
RES = A / "results"
T = json.load(open(RES / "tests.json"))
K = json.load(open(RES / "km_enum.json"))
H = [l.rstrip("\n").split("\t") for l in open(RES / "km_histories.tsv")][1:]
hist = {h[0]: {"d9": int(h[1]), "d12": int(h[2]), "risk": [int(x) for x in h[3].split(",")],
               "S9": float(h[5]), "S12": float(h[6])} for h in H}
assert len(hist) == 2

o, p = T["orr"], T["pfs"]
st = o["strata"]
pc = hist["placebo"]
om = hist["ompenaclid"]
post = K["placebo"]["posted"]
posto = K["ompenaclid"]["posted"]
z90 = stats.norm.ppf(0.95)

# Naive comparison of the two 12-month estimates (reconstructed values, equal to the midpoints of the posted 90%
# intervals; SE from the posted 90% limits)
se1 = (posto["12"][2] - posto["12"][1]) / 100 / (2 * z90)
se0 = (post["12"][2] - post["12"][1]) / 100 / (2 * z90)
z12 = (om["S12"] - pc["S12"]) / sqrt(se1 ** 2 + se0 ** 2)
p12 = float(2 * stats.norm.sf(abs(z12)))

n = {
    "record": T["record"],
    "orr": {
        "responders_ompenaclid": o["ompenaclid"][0], "n_ompenaclid": o["ompenaclid"][1],
        "responders_placebo": o["placebo"][0], "n_placebo": o["placebo"][1],
        "n_randomized": o["ompenaclid"][1] + o["placebo"][1],
        "rate_pct": round(100 * o["rate_ompenaclid"], 1),
        "prior_bev": st["prior_bev"], "no_prior_bev": st["no_prior_bev"],
        "prior_bev_pct": [round(100 * st["prior_bev"][0] / st["prior_bev"][1], 1), round(100 * st["prior_bev"][2] / st["prior_bev"][3], 1)],
        "no_prior_bev_pct": [round(100 * st["no_prior_bev"][0] / st["no_prior_bev"][1], 1), round(100 * st["no_prior_bev"][2] / st["no_prior_bev"][3], 1)],
        "o_minus_e_prior_bev": round(o["o_minus_e"]["prior_bev"], 3),
        "o_minus_e_no_prior_bev": round(o["o_minus_e"]["no_prior_bev"], 3),
        "expected": round(o["E"], 3),
        "z": round(o["z"], 3),
        "posted_p": o["posted_p_text"],
        "p_one_sided": round(o["p_one_sided"], 3), "p_two_sided": round(o["p_two_sided"], 3),
        "p_exact_one_sided": round(o["p_exact_one_sided"], 3), "p_mid": round(o["p_mid"], 3),
        "p_one_sided_cc": round(o["p_one_sided_cc"], 3),
        "mh_rd": round(o["mh_rd"], 3) + 0.0, "p_mh_rd_one_sided": round(o["p_mh_rd_one_sided"], 3),
        "p_zelen": round(o["p_zelen"], 3),
        "n_no_prior_bev": st["no_prior_bev"][1] + st["no_prior_bev"][3],
        "newcombe_pts": round(100 * o["newcombe_hi"], 1),
    },
    "pfs": {
        "posted_p": p["posted_p"], "hr": round(p["hr"], 2), "hr3": p["hr"],
        "ci90": [round(p["ci90_lo"], 3), round(p["ci90_hi"], 3)],
        "p_one_sided": round(p["p_one_sided"], 3), "p_two_sided": round(p["p_two_sided"], 3),
        "two_sided_minus_posted": round(p["p_two_sided"] - p["posted_p"], 3),
    },
    "os": {
        "posted_9m": [posto["9"][0], post["9"][0]], "posted_12m": [posto["12"][0], post["12"][0]],
        "ci90_9m_placebo": [round(post["9"][1], 1), round(post["9"][2], 1)],
        "ci90_12m_placebo": [round(post["12"][1], 1), round(post["12"][2], 1)],
        "ci90_ompenaclid": [round(posto["12"][1], 1), round(posto["12"][2], 1)],
        "n_histories_ompenaclid": K["ompenaclid"]["main"]["n_12"],
        "n_histories_placebo": K["placebo"]["main"]["n_12"],
        "n_histories_z1645": K["placebo"]["z_1.645"]["n_9"] + K["ompenaclid"]["z_1.645"]["n_9"],
        "n_histories_tol10": K["placebo"]["tol_x10"]["n_12"],
        "deaths_9m": [om["d9"], pc["d9"]], "deaths_12m": [om["d12"], pc["d12"]], "deaths_total_12m": om["d12"] + pc["d12"],
        "placebo_risk_sets": pc["risk"], "ompenaclid_risk_sets": om["risk"],
        "last_risk_set_placebo": pc["risk"][-1],
        "placebo_risk_before_last": pc["risk"][-2],
        "censored_before_last_death": o["placebo"][1] - pc["d9"] - pc["risk"][-1],
        "S9_placebo": round(pc["S9"], 3), "S12_placebo": round(pc["S12"], 3),
        "S9_placebo_pct": round(100 * pc["S9"], 1), "S12_placebo_pct": round(100 * pc["S12"], 1),
        "S12_ompenaclid_pct": round(100 * om["S12"], 1),
        "last_step_fraction": [pc["risk"][-1] - 1, pc["risk"][-1]],
        "naive_z_12m": round(z12, 2), "naive_p_12m": round(p12, 3),
    },
    "deaths_ae": T["deaths_ae"],
    "fisher_deaths": round(T["fisher_deaths"], 3),
    "z_quantile": round(K["z_exact"], 4),
}
json.dump(n, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(n, indent=1, sort_keys=True))

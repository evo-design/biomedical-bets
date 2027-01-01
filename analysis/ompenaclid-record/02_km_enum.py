"""Enumerate the Kaplan-Meier histories that reproduce the posted overall-survival landmarks of NCT05983367.

The record posts, for each arm of 38 randomized patients, the Kaplan-Meier survival at 9 and 12 months with a 90%
confidence interval to four decimals. A Kaplan-Meier history is the sequence of numbers at risk at each death; patients
censored between deaths only lower the next number at risk. For every sequence of strictly decreasing risk-set sizes
we compute the estimate S = prod((r-1)/r) and the Greenwood variance S^2 * sum(1/(r(r-1))), and keep the sequences
whose untransformed (plain) 90% interval S +/- z*SE matches both posted limits to within half a unit of their last
printed digit. Tied deaths need not be enumerated separately: d deaths at r give the same estimate and Greenwood term
as d single deaths at r, r-1, ..., r-d+1. The 12-month histories must extend a matching 9-month history; we also
repeat the search with a tolerance ten times wider and with z rounded to 1.645.

Writes results/km_histories.tsv (one row per matching history) and results/km_enum.json (counts per search).
"""
import json
import sys
from math import log, sqrt
from pathlib import Path

from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
RES = A / "results"
RES.mkdir(exist_ok=True)
J = json.load(open(DATA / "ompenaclid-record" / "docs" / "NCT05983367.json"))

os_m = [m for m in J["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"] if m["title"] == "Overall Survival (OS)"]
assert len(os_m) == 1
os_m = os_m[0]
assert os_m["dispersionType"] == "90% Confidence Interval"
arm_of = {g["id"]: ("ompenaclid" if g["title"].startswith("Ompenaclid") else "placebo") for g in os_m["groups"]}
posted = {}
for c in os_m["classes"]:
    month = {"OS rate at 9 months": 9, "OS rate at 12 months": 12}[c["title"]]
    den = {x["groupId"]: int(x["value"]) for x in c.get("denoms", os_m.get("denoms"))[0]["counts"]}
    for meas in c["categories"][0]["measurements"]:
        arm = arm_of[meas["groupId"]]
        posted.setdefault(arm, {"n": den[meas["groupId"]]})[month] = (
            float(meas["value"]), float(meas["lowerLimit"]), float(meas["upperLimit"]))

Z_EXACT = float(stats.norm.ppf(0.95))


def enumerate_hist(start, lo, hi, z, tol, n0):
    """All strictly decreasing risk-set sequences extending `start` whose KM estimate and plain Greenwood interval
    match (lo, hi), both given as proportions. Depth-first with two prunes: S must stay above the target, and the
    Greenwood sum still available must be able to absorb the remaining log decrement."""
    S_t = (lo + hi) / 2
    se_t = (hi - lo) / (2 * z)
    G_t = (se_t / S_t) ** 2
    S0, G0 = 1.0, 0.0
    for r in start:
        S0 *= (r - 1) / r
        G0 += 1 / (r * (r - 1))
    out = []
    Smin = S_t - 4 * tol
    # largest Greenwood sum any matching history can have: the upper limit may sit tol above, and S tol below, target
    G_hi = ((se_t + tol / z) / (S_t - tol)) ** 2
    Gmax = max(G_t * (1 + 1e-3) + 1e-9, G_hi)

    def ok(S, G):
        se = S * sqrt(G)
        return abs(S - z * se - lo) <= tol and abs(S + z * se - hi) <= tol

    def rec(path, S, G, m):
        if S < Smin or G > Gmax:
            return
        if ok(S, G):
            out.append(tuple(path))
        if S - S_t < 2 * tol:
            return
        L = log(S / S_t)
        g = Gmax - G          # remaining Greenwood budget, from the loosest bound so that no match is pruned
        for r in range(m, 1, -1):
            # Greenwood cost per unit of log decrement at risk size r; it grows as r falls, so stop once even r is
            # too expensive for the remaining budget.
            ratio = (1 / (r * (r - 1))) / log(r / (r - 1))
            if g < L * ratio - 1e-6:
                break
            rec(path + [r], S * (r - 1) / r, G + 1 / (r * (r - 1)), r - 1)

    rec(list(start), S0, G0, (start[-1] - 1) if start else n0)
    return out


TOL = 0.5e-6 + 1e-12   # limits are printed to four decimals of a percentage: half a unit is 5e-7 as a proportion
rows, summary = [], {}
for arm in ("ompenaclid", "placebo"):
    p = posted[arm]
    n0 = p["n"]
    l9, u9 = p[9][1] / 100, p[9][2] / 100
    l12, u12 = p[12][1] / 100, p[12][2] / 100
    s = {}
    for tag, z, tol in (("main", Z_EXACT, TOL), ("tol_x10", Z_EXACT, 10 * TOL), ("z_1.645", 1.645, TOL)):
        h9 = enumerate_hist((), l9, u9, z, tol, n0)
        h12 = [h for h0 in h9 for h in enumerate_hist(h0, l12, u12, z, tol, n0)]
        s[tag] = {"n_9": len(h9), "n_12": len(h12)}
        if tag == "main":
            for h in h12:
                k9 = [x for x in h9 if h[:len(x)] == x]
                assert len(k9) == 1
                d9 = len(k9[0])
                S9 = S12 = 1.0
                for i, r in enumerate(h):
                    S12 *= (r - 1) / r
                    if i < d9:
                        S9 = S12
                rows.append([arm, d9, len(h), ",".join(map(str, h)), h[-1], f"{S9:.6f}", f"{S12:.6f}"])
    s["posted"] = {str(k): v for k, v in p.items()}
    summary[arm] = s

with open(RES / "km_histories.tsv", "w") as f:
    f.write("arm\tdeaths_by_9m\tdeaths_by_12m\trisk_sets\tlast_risk_set\tS_9m\tS_12m\n")
    for r in sorted(rows):
        f.write("\t".join(map(str, r)) + "\n")
summary["z_exact"] = Z_EXACT
summary["tol"] = TOL
json.dump(summary, open(RES / "km_enum.json", "w"), indent=1, sort_keys=True)
print(json.dumps(summary, indent=1, sort_keys=True))
print(open(RES / "km_histories.tsv").read())

"""Recompute the posted tests of the randomized ompenaclid trial (NCT05983367) from its ClinicalTrials.gov record.

Reads the cached API v2 record (DATA/ompenaclid-record/docs/NCT05983367.json) and writes
  results/record_extract.tsv  the posted values used below (outcome, class, arm, n, value, limits, P and its label)
  results/tests.json          the stratified response tests, the PFS P values implied by the posted hazard ratio,
                              the response-rate difference and the all-cause deaths of the adverse-event module.

Response (primary endpoint): two strata (prior bevacizumab yes/no). We compute the Cochran-Mantel-Haenszel statistic
(no continuity correction; one-sided upper and two-sided P), the continuity-corrected one-sided P, the exact
conditional one-sided P and mid-P (sum of the two hypergeometric distributions), the Mantel-Haenszel risk difference
with the Sato variance (protocol section 9.3.2.2 names it for the interval of the difference), and Zelen's exact test of a common odds ratio.
PFS: the posted log-rank P is compared with the one- and two-sided P implied by the posted hazard ratio and its
90% interval (normal approximation on the log scale).
"""
import json
import sys
from math import comb, log, sqrt
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
RES = A / "results"
RES.mkdir(exist_ok=True)
REC = DATA / "ompenaclid-record" / "docs" / "NCT05983367.json"
J = json.load(open(REC))

om = J["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
rows = []
for m in om:
    groups = {g["id"]: g["title"] for g in m.get("groups", [])}
    for c in m.get("classes", []):
        den = c.get("denoms", m.get("denoms"))
        dd = {x["groupId"]: x["value"] for x in den[0]["counts"]} if den else {}
        for cat in c["categories"]:
            for meas in cat["measurements"]:
                rows.append([m["title"], c.get("title", ""), groups[meas["groupId"]], dd.get(meas["groupId"], ""),
                             meas.get("value", ""), meas.get("lowerLimit", ""), meas.get("upperLimit", ""), "", ""])
    for a in m.get("analyses", []):
        rows.append([m["title"], "ANALYSIS: " + a.get("statisticalMethod", ""), "", "", a.get("paramValue", "") or "",
                     a.get("ciLowerLimit", "") or "", a.get("ciUpperLimit", "") or "", a.get("pValue", ""),
                     a.get("pValueComment", "")])
with open(RES / "record_extract.tsv", "w") as f:
    f.write("outcome\tclass\tarm\tn\tvalue\tlower\tupper\tp_value\tp_comment\n")
    for r in rows:
        f.write("\t".join(str(x).replace("\t", " ") for x in r) + "\n")


def measure(title):
    ms = [m for m in om if m["title"] == title]
    assert len(ms) == 1, title
    return ms[0]


def counts(m, class_title):
    """Return {arm: (value, n)} for one class of a count outcome; arm OG000 = ompenaclid, OG001 = placebo."""
    c = [c for c in m["classes"] if c.get("title", "") == class_title]
    assert len(c) == 1, class_title
    c = c[0]
    den = {x["groupId"]: int(x["value"]) for x in c.get("denoms", m.get("denoms"))[0]["counts"]}
    val = {x["groupId"]: int(x["value"]) for x in c["categories"][0]["measurements"]}
    return {g: (val[g], den[g]) for g in ("OG000", "OG001")}


groups = {g["id"]: g["title"] for g in measure("Objective Response Rate")["groups"]}
assert groups["OG000"].startswith("Ompenaclid") and groups["OG001"].startswith("Placebo"), groups

orr = measure("Objective Response Rate")
overall = counts(orr, "All randomized participants")
strata = {}
for name, cls in (("prior_bev", "Participants treated with prior bevacizumab"),
                  ("no_prior_bev", "Participants untreated with prior bevacizumab")):
    c = counts(orr, cls)
    strata[name] = (c["OG000"][0], c["OG000"][1], c["OG001"][0], c["OG001"][1])
assert sum(s[0] for s in strata.values()) == overall["OG000"][0]
assert sum(s[2] for s in strata.values()) == overall["OG001"][0]
orr_an = orr["analyses"][0]

# --- CMH ---
O = E = V = 0.0
pmfs = []
oe = {}
for k, (a, n1, c, n0) in strata.items():
    N = n1 + n0
    m1 = a + c
    e = m1 * n1 / N
    O += a
    E += e
    V += n1 * n0 * m1 * (N - m1) / (N * N * (N - 1))
    oe[k] = a - e
    lo, hi = max(0, m1 - n0), min(m1, n1)
    pmfs.append((lo, np.array([comb(n1, i) * comb(n0, m1 - i) / comb(N, m1) for i in range(lo, hi + 1)])))
z = (O - E) / sqrt(V)
p_one = float(stats.norm.sf(z))
p_two = float(stats.chi2.sf(z * z, 1))
p_one_cc = float(stats.norm.sf((O - E - 0.5) / sqrt(V)))
(l1, p1), (l2, p2) = pmfs
conv = np.convolve(p1, p2)
support = np.arange(l1 + l2, l1 + l2 + len(conv))
T = int(O)
p_exact = float(conv[support >= T].sum())
p_mid = float(conv[support > T].sum() + 0.5 * conv[support == T].sum())

# --- MH risk difference with Sato variance (protocol 9.3.2.2) ---
W = sum(n1 * n0 / (n1 + n0) for a, n1, c, n0 in strata.values())
num = P_ = Q_ = 0.0
for a, n1, c, n0 in strata.values():
    N = n1 + n0
    num += n1 * n0 / N * (a / n1 - c / n0)
    P_ += (n1 * n1 * c - n0 * n0 * a + n1 * n0 * (n0 - n1) / 2) / N ** 2
    Q_ += (a * (n0 - c) + c * (n1 - a)) / (2 * N)
rd = num / W
se_sato = sqrt((rd * P_ + Q_) / W ** 2)
p_rd_one = float(stats.norm.sf(rd / se_sato))

# --- Zelen exact test of homogeneity of the odds ratio ---
probs = {}
for i, a1 in enumerate(range(l1, l1 + len(p1))):
    j = T - a1 - l2
    if 0 <= j < len(p2):
        probs[a1] = p1[i] * p2[j]
tot = sum(probs.values())
pobs = probs[strata["prior_bev"][0]] / tot
p_zelen = float(sum(v / tot for v in probs.values() if v / tot <= pobs + 1e-12))

# --- Newcombe hybrid score interval for the overall response difference ---
def wilson(x, n, zz=stats.norm.ppf(0.975)):
    p = x / n
    d = 1 + zz * zz / n
    mid = (p + zz * zz / (2 * n)) / d
    h = zz * sqrt(p * (1 - p) / n + zz * zz / (4 * n * n)) / d
    return mid - h, mid + h


(x1, n1), (x2, n2) = overall["OG000"], overall["OG001"]
q1, q2 = x1 / n1, x2 / n2
w1, w2 = wilson(x1, n1), wilson(x2, n2)
diff = q1 - q2
nc_lo = diff - sqrt((q1 - w1[0]) ** 2 + (w2[1] - q2) ** 2)
nc_hi = diff + sqrt((w1[1] - q1) ** 2 + (q2 - w2[0]) ** 2)

# --- PFS: P implied by the posted hazard ratio and 90% interval ---
pfs = measure("Progression-Free Survival (PFS)")
pfs_an = pfs["analyses"][0]
hr, lo90, hi90 = float(pfs_an["paramValue"]), float(pfs_an["ciLowerLimit"]), float(pfs_an["ciUpperLimit"])
assert pfs_an["ciPctValue"] == "90"
se_loghr = (log(hi90) - log(lo90)) / (2 * stats.norm.ppf(0.95))
z_hr = log(hr) / se_loghr
pfs_one = float(stats.norm.cdf(z_hr))
pfs_two = float(2 * stats.norm.cdf(-abs(z_hr)))

# --- all-cause deaths in the adverse-event module ---
deaths = {}
for g in J["resultsSection"]["adverseEventsModule"]["eventGroups"]:
    arm = "ompenaclid" if g["title"].startswith("Ompenaclid") else "placebo"
    deaths[arm] = (int(g["deathsNumAffected"]), int(g["deathsNumAtRisk"]))
fisher_deaths = float(stats.fisher_exact([[deaths["ompenaclid"][0], deaths["ompenaclid"][1] - deaths["ompenaclid"][0]],
                                          [deaths["placebo"][0], deaths["placebo"][1] - deaths["placebo"][0]]])[1])

status = J["protocolSection"]["statusModule"]
out = {
    "record": {
        "nct": J["protocolSection"]["identificationModule"]["nctId"],
        "last_update_posted": status["lastUpdatePostDateStruct"]["date"],
        "results_first_posted": status["resultsFirstPostDateStruct"]["date"],
        "overall_status": status["overallStatus"],
        "why_stopped": status.get("whyStopped", ""),
        "version_holder": J["derivedSection"]["miscInfoModule"]["versionHolder"],
    },
    "orr": {
        "ompenaclid": list(overall["OG000"]), "placebo": list(overall["OG001"]),
        "strata": {k: list(v) for k, v in strata.items()},
        "posted_p": float(orr_an["pValue"]), "posted_p_text": orr_an["pValue"],
        "posted_method": orr_an["statisticalMethod"], "posted_comment": orr_an["pValueComment"],
        "o_minus_e": {k: round(v, 12) for k, v in oe.items()},
        "O": O, "E": E, "V": V, "z": z,
        "p_one_sided": p_one, "p_two_sided": p_two, "p_one_sided_cc": p_one_cc,
        "p_exact_one_sided": p_exact, "p_mid": p_mid,
        "mh_rd": rd, "mh_rd_sato_se": se_sato, "p_mh_rd_one_sided": p_rd_one,
        "p_zelen": p_zelen,
        "diff": diff, "newcombe_lo": nc_lo, "newcombe_hi": nc_hi,
        "rate_ompenaclid": q1, "rate_placebo": q2,
    },
    "pfs": {
        "posted_p": float(pfs_an["pValue"]), "posted_method": pfs_an["statisticalMethod"],
        "posted_comment": pfs_an["pValueComment"], "hr": hr, "ci90_lo": lo90, "ci90_hi": hi90,
        "se_loghr": se_loghr, "z": z_hr, "p_one_sided": pfs_one, "p_two_sided": pfs_two,
    },
    "deaths_ae": {k: list(v) for k, v in deaths.items()},
    "fisher_deaths": fisher_deaths,
}
json.dump(out, open(RES / "tests.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1, sort_keys=True))

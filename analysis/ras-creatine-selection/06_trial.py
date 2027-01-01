"""Randomized ompenaclid trial (NCT05983367, RAS-mutant patients only): response by arm from the posted record, with a
Newcombe hybrid score 95% interval for the difference. Writes results/trial.json."""
import json
import sys
from math import sqrt
from pathlib import Path

from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
RES = A / "results"
RES.mkdir(exist_ok=True)
J = json.load(open(DATA / "ras-creatine-selection" / "docs" / "NCT05983367.json"))
m = [o for o in J["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"] if o["type"] == "PRIMARY"]
assert len(m) == 1 and m[0]["title"] == "Objective Response Rate"
m = m[0]
c = [c for c in m["classes"] if c.get("title") == "All randomized participants"][0]
den = {x["groupId"]: int(x["value"]) for x in c.get("denoms", m.get("denoms"))[0]["counts"]}
val = {x["groupId"]: int(x["value"]) for x in c["categories"][0]["measurements"]}
groups = {g["id"]: g["title"] for g in m["groups"]}
assert groups["OG000"].startswith("Ompenaclid") and groups["OG001"].startswith("Placebo")


def wilson(x, n, z=stats.norm.ppf(0.975)):
    p = x / n
    d = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / d
    h = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return mid - h, mid + h


x1, n1, x2, n2 = val["OG000"], den["OG000"], val["OG001"], den["OG001"]
p1, p2 = x1 / n1, x2 / n2
(l1, u1), (l2, u2) = wilson(x1, n1), wilson(x2, n2)
d = p1 - p2
out = {"ompenaclid": [x1, n1], "placebo": [x2, n2], "rate_ompenaclid": p1, "rate_placebo": p2, "diff": d,
       "newcombe_lo": d - sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2), "newcombe_hi": d + sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2),
       "wilson_ompenaclid": [l1, u1], "wilson_placebo": [l2, u2],
       "status": J["protocolSection"]["statusModule"]["overallStatus"],
       "last_update_posted": J["protocolSection"]["statusModule"]["lastUpdatePostDateStruct"]["date"]}
# Earlier single-arm phase 1b/2 study (ESMO 2024 poster 575P, best-response table): partial responses in 14 of 34
# evaluable RAS-mutant and 2 of 9 RAS wild-type patients (nonrandomized). Two-sided Fisher exact test.
PH1 = {"ras": [14, 34], "wt": [2, 9]}
out["phase1_fisher_p"] = float(stats.fisher_exact([[14, 34 - 14], [2, 9 - 2]])[1])
out["phase1"] = PH1
json.dump(out, open(RES / "trial.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1, sort_keys=True))

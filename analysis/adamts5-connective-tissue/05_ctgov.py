"""Posted adverse events of the largest systemic ADAMTS5 inhibitor trial (NCT03595618, 52 weeks of aldumastat or placebo
in knee osteoarthritis): serious events whose term mentions hernia, prolapse, rupture, tendon or fascia, by arm.

Input:  DATA/adamts5-connective-tissue/dl/ctgov/NCT03595618.json (ClinicalTrials.gov API v2)
Output: results/ctgov.json
"""
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
TERMS = re.compile(r"hernia|prolapse|ruptur|tendon|fascia|dupuytren", re.I)


def main():
    d = json.load(open(DATA / "adamts5-connective-tissue" / "dl" / "ctgov" / "NCT03595618.json"))
    ps = d["protocolSection"]
    ae = d["resultsSection"]["adverseEventsModule"]
    groups = {g["id"]: g for g in ae["eventGroups"]}
    placebo = [k for k, g in groups.items() if "placebo" in g["title"].lower()]
    drug = [k for k in groups if k not in placebo]
    if len(placebo) != 1 or not drug:
        raise RuntimeError(f"unexpected arms: {[g['title'] for g in groups.values()]}")
    at_risk = {k: g["seriousNumAtRisk"] for k, g in groups.items()}
    hits = []
    for kind in ("seriousEvents", "otherEvents"):
        for e in ae.get(kind, []):
            if TERMS.search(e["term"]):
                hits.append({"kind": kind, "term": e["term"], "organ": e.get("organSystem"),
                             "by_arm": {groups[s["groupId"]]["title"]: s.get("numAffected", 0) for s in e["stats"]},
                             "drug": sum(s.get("numAffected", 0) for s in e["stats"] if s["groupId"] in drug),
                             "placebo": sum(s.get("numAffected", 0) for s in e["stats"] if s["groupId"] in placebo)})
    hits.sort(key=lambda h: (h["kind"], h["term"]))
    hern = [h for h in hits if re.search("hernia", h["term"], re.I)]
    out = {
        "nct": ps["identificationModule"]["nctId"], "status": ps["statusModule"]["overallStatus"],
        "enrollment": ps["designModule"]["enrollmentInfo"]["count"], "timeframe": ae.get("timeFrame"),
        "other_events_threshold_pct": float(ae.get("frequencyThreshold")),
        "arms": {g["title"]: at_risk[k] for k, g in groups.items()},
        "n_drug": sum(at_risk[k] for k in drug), "n_placebo": sum(at_risk[k] for k in placebo),
        "n_serious_drug": sum(groups[k]["seriousNumAffected"] for k in drug),
        "n_serious_placebo": sum(groups[k]["seriousNumAffected"] for k in placebo),
        "matches": hits,
        "hernia_serious_drug": sum(h["drug"] for h in hern if h["kind"] == "seriousEvents"),
        "hernia_serious_placebo": sum(h["placebo"] for h in hern if h["kind"] == "seriousEvents"),
    }
    json.dump(out, open(RES / "ctgov.json", "w"), indent=1, sort_keys=True)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()

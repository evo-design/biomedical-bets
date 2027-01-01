"""Fepixnebart (LY3016859) trial records from the ClinicalTrials.gov API v2: design, primary outcome, and arthralgia.

NCT04456686 (completed phase 2 in osteoarthritis pain, the osteoarthritis appendix of the master protocol) and
NCT05986292 (chronic pain master protocol; its record registers one outcome and lists the appendices). Lists every
registered outcome so that the absence of joint-structure (imaging) outcomes is checked, not assumed.
Output: results/trial.json.
"""
import json
import re

from common import IN, RES, log

STRUCT = re.compile(r"joint space|radiograph|x-ray|MRI|magnetic resonance|cartilage|structur|Kellgren|JSW|"
                    r"osteonecrosis|rapidly progressive", re.I)
out = {}
for nct in ["NCT04456686", "NCT05986292"]:
    d = json.loads((IN / "ctgov" / f"{nct}.json").read_text())
    ps = d["protocolSection"]
    om = ps.get("outcomesModule", {})
    outcomes = [("primary", o["measure"], o.get("timeFrame", "")) for o in om.get("primaryOutcomes", [])] + \
               [("secondary", o["measure"], o.get("timeFrame", "")) for o in om.get("secondaryOutcomes", [])]
    rec = dict(title=ps["identificationModule"]["briefTitle"], phases=ps["designModule"].get("phases"),
               status=ps["statusModule"].get("overallStatus"),
               start=ps["statusModule"].get("startDateStruct", {}).get("date"),
               completion=ps["statusModule"].get("completionDateStruct", {}).get("date"),
               arms=[a["label"] for a in ps["armsInterventionsModule"]["armGroups"]],
               n_outcomes=len(outcomes), outcomes=outcomes,
               structural_outcomes=[o for o in outcomes if STRUCT.search(o[1])])
    rs = d.get("resultsSection")
    if rs:
        m = rs["outcomeMeasuresModule"]["outcomeMeasures"][0]
        groups = {g["id"]: g["title"] for g in m["groups"]}
        vals = {groups[x["groupId"]]: float(x["value"]) for c in m["classes"] for cat in c["categories"]
                for x in cat["measurements"]}
        wk = re.findall(r"Week\s*(\d+)", m.get("timeFrame") or "")
        if len(wk) != 1:
            raise RuntimeError(f"{nct}: cannot read the week from the primary time frame {m.get('timeFrame')!r}")
        rec["primary_weeks"] = int(wk[0])
        rec["outcome_weeks"] = sorted({int(w) for o in outcomes for w in re.findall(r"Week\s*(\d+)", o[2])})
        rec["primary_result"] = dict(title=m["title"], timeFrame=m.get("timeFrame"), values=vals,
                                     analyses=[dict(method=a.get("statisticalMethod"), param=a.get("paramValue"))
                                               for a in m.get("analyses", [])])
        ae = rs["adverseEventsModule"]
        aw = re.findall(r"Week\s*(\d+)", ae.get("timeFrame") or "")
        if len(aw) != 1:
            raise RuntimeError(f"{nct}: cannot read the week from the adverse-event time frame {ae.get('timeFrame')!r}")
        rec["ae_weeks"] = int(aw[0])
        eg = {g["id"]: g["title"] for g in ae["eventGroups"]}
        rec["at_risk"] = {g["title"]: g.get("otherNumAtRisk") for g in ae["eventGroups"]}
        rec["arthralgia"] = {eg[s["groupId"]]: [s.get("numAffected"), s.get("numAtRisk")]
                             for e in ae.get("otherEvents", []) if e["term"] == "Arthralgia" for s in e["stats"]}
    out[nct] = rec
    log(nct, json.dumps({k: v for k, v in rec.items() if k != "outcomes"}, indent=1))
(RES / "trial.json").write_text(json.dumps(out, indent=1))

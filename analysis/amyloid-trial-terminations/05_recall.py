#!/usr/bin/env python3
"""Recall check: do the condition queries and keyword rules capture the class trials found by drug name?

    python3 -I analysis/amyloid-trial-terminations/05_recall.py

The "drugcheck" download searched ClinicalTrials.gov by intervention name for the antibodies and secretase
inhibitors (Phase 2 or 3, any condition). Among those that ended COMPLETED or TERMINATED, have Phase 2 or 3 as their
highest phase and name Alzheimer's disease, cognitive impairment or dementia in their conditions or titles, count how
many sit in the analysis frame as class trials, and compare the terminated share of captured and missed trials.
Writes results/recall.tsv (one row per drug-name trial) and results/recall_summary.json.
"""
import gzip
import json
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RAW, RES  # noqa: E402

PHASE_RANK = {"EARLY_PHASE1": 0, "PHASE1": 1, "PHASE2": 2, "PHASE3": 3, "PHASE4": 4}
AD = re.compile(r"alzheimer|cognitive|dementia|memory|amyloid", re.I)


def main():
    d = RAW / "drugcheck"
    man = json.loads((d / "manifest.json").read_text())
    rows = []
    for f in sorted(d.glob("page_*.json.gz")):
        for s in json.load(gzip.open(f, "rt")):
            ps = s["protocolSection"]
            idm, stm = ps["identificationModule"], ps["statusModule"]
            phases = ps.get("designModule", {}).get("phases", [])
            conds = " | ".join(ps.get("conditionsModule", {}).get("conditions", []))
            ivs = " | ".join(i.get("name", "") for i in ps.get("armsInterventionsModule", {}).get("interventions", []))
            rows.append(dict(nct_id=idm["nctId"], brief_title=idm.get("briefTitle", ""),
                             overall_status=stm.get("overallStatus", ""),
                             highest_phase=max(phases, key=lambda p: PHASE_RANK.get(p, -1)) if phases else "",
                             conditions=conds, interventions=ivs,
                             ad=bool(AD.search(conds + " " + idm.get("briefTitle", "") + " " +
                                               idm.get("officialTitle", "")))))
    r = pd.DataFrame(rows)
    if len(r) != man["n_records"]:
        raise RuntimeError(f"drugcheck: parsed {len(r)} records, manifest says {man['n_records']}")
    r = r[r.highest_phase.isin(["PHASE2", "PHASE3"]) & r.overall_status.isin(["COMPLETED", "TERMINATED"]) & r.ad]
    fr = pd.read_csv(RES / "frame.tsv", sep="\t", keep_default_na=False, na_values=[""])
    fr = fr[fr.in_frame.astype(bool)]
    cls = dict(zip(fr.nct_id, fr.AS))
    r["in_frame"] = r.nct_id.isin(cls)
    r["captured"] = r.nct_id.map(lambda x: cls.get(x, 0) == 1)
    r["term"] = (r.overall_status == "TERMINATED").astype(int)
    r = r.sort_values("nct_id")
    r.to_csv(RES / "recall.tsv", sep="\t", index=False)
    cap, mis = r[r.captured], r[~r.captured]
    out = dict(n_drugname=int(len(r)), n_captured=int(len(cap)), n_missed=int(len(mis)),
               term_captured=int(cap.term.sum()), term_missed=int(mis.term.sum()),
               n_frame_class=int((fr.AS == 1).sum()),
               n_frame_class_found_by_name=int(fr[(fr.AS == 1)].nct_id.isin(set(r.nct_id)).sum()))
    (RES / "recall_summary.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps(out, indent=1))
    with pd.option_context("display.width", 220, "display.max_colwidth", 70):
        print(mis[["nct_id", "overall_status", "in_frame", "interventions", "conditions"]].to_string())


if __name__ == "__main__":
    main()
